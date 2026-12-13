//! Arecibo–GBT 70 cm PDS Level 2 reference rasters.
use anyhow::{ensure, Context, Result};
use std::{collections::BTreeMap, fs, path::Path};
pub struct Map {
    pub polar: bool,
    pub degrees: bool,
    pixels: Vec<u8>,
    width: usize,
    height: usize,
    scale: f64,
    sample: f64,
    line: f64,
    longitude: f64,
}

impl Map {
    pub fn open(path: &str) -> Result<Self> {
        let label = fs::read_to_string(Path::new(path).with_extension("lbl"))?;
        let values: BTreeMap<_, _> = label
            .lines()
            .filter_map(|line| line.split_once('='))
            .map(|(k, v)| (k.trim(), v.split_whitespace().next().unwrap_or("")))
            .collect();
        let find = |key| {
            values
                .get(key)
                .copied()
                .with_context(|| format!("missing PDS key {key}"))
        };
        let num = |key| -> Result<f64> { Ok(find(key)?.parse()?) };
        let polar = values.get("MAP_PROJECTION_TYPE") == Some(&"\"POLAR");
        ensure!(polar || find("MAP_PROJECTION_TYPE")? == "SINUSOIDAL");
        ensure!(find("SAMPLE_TYPE")? == "IEEE_REAL" && find("SAMPLE_BITS")? == "32");
        ensure!(num("CENTER_LATITUDE")? == if polar { -90. } else { 0. });
        ensure!(num("MAP_PROJECTION_ROTATION")? == 0.);
        let width = find("LINE_SAMPLES")?.parse::<usize>()?;
        let height = find("LINES")?.parse::<usize>()?;
        let pixels = fs::read(path)?;
        ensure!(width > 3 && height > 3 && pixels.len() == 4 * width * height);
        // The archived south-pole incidence raster stores degrees despite its RADIAN label.
        // Verify the units from its distribution before accepting that exceptional product.
        let degrees = find("PRODUCT_ID")?.trim_matches('"') == "SPOLE_INC_LEVEL2";
        if degrees {
            let mut sample: Vec<_> = pixels
                .chunks_exact(4)
                .step_by(104729)
                .map(|p| f32::from_be_bytes(p.try_into().unwrap()))
                .filter(|x| *x > 1e-6)
                .collect();
            ensure!(sample.len() > 32);
            let k = sample.len() / 2;
            ensure!((30. ..90.).contains(sample.select_nth_unstable_by(k, f32::total_cmp).1));
        }
        Ok(Self {
            polar,
            degrees,
            pixels,
            width,
            height,
            scale: num("A_AXIS_RADIUS")? * (std::f64::consts::PI / 180.)
                / (num("MAP_SCALE")? / 1000.),
            sample: if polar {
                (width as f64 - 1.) / 2.
            } else {
                num("SAMPLE_PROJECTION_OFFSET")?
            },
            line: if polar {
                (height as f64 - 1.) / 2.
            } else {
                num("LINE_PROJECTION_OFFSET")?
            },
            longitude: num("CENTER_LONGITUDE")?,
        })
    }

    pub fn sample(&self, lon: f64, lat: f64) -> Option<f64> {
        let dl = (lon - self.longitude + 180.).rem_euclid(360.) - 180.;
        let (x, y) = if self.polar {
            let r = 2.0 * (0.5 * (lat + 90.).to_radians()).tan().to_degrees() * self.scale;
            (
                self.sample + r * dl.to_radians().cos(),
                self.line + r * dl.to_radians().sin(),
            )
        } else {
            (
                self.sample + dl * self.scale * lat.to_radians().cos() - 0.5,
                self.line - lat * self.scale - 0.5,
            )
        };
        let (x, y) = (x.round(), y.round());
        if x < 1. || y < 1. || x >= (self.width - 1) as f64 || y >= (self.height - 1) as f64 {
            return None;
        }
        let mut sum = 0.;
        for j in y as usize - 1..=y as usize + 1 {
            for i in x as usize - 1..=x as usize + 1 {
                let k = 4 * (j * self.width + i);
                let v = f32::from_be_bytes(self.pixels[k..k + 4].try_into().unwrap());
                // The archive uses zero and 1e-19 for blanks.
                if !v.is_finite() || v <= 0. || v == 1e-19_f32 {
                    return None;
                }
                sum += f64::from(v);
            }
        }
        Some(sum / 9.)
    }
}
