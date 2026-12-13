//! Compare FAST power with a 70 cm Arecibo–GBT Level 2 reference quadrangle.
use anyhow::{ensure, Context, Result};
use lunar_sar::{
    read_vec, save_vec,
    spice::{add, mul, norm, sub},
    text,
};
#[allow(dead_code)]
#[path = "patch_support/frame.rs"]
mod frame;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
use std::{collections::BTreeMap, fs, path::Path};

struct Map {
    pixels: Vec<u8>,
    width: usize,
    height: usize,
    scale: f64,
    sample: f64,
    line: f64,
    longitude: f64,
}

impl Map {
    fn open(path: &str) -> Result<Self> {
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
        ensure!(find("MAP_PROJECTION_TYPE")? == "SINUSOIDAL");
        ensure!(find("SAMPLE_TYPE")? == "IEEE_REAL" && find("SAMPLE_BITS")? == "32");
        ensure!(num("CENTER_LATITUDE")? == 0. && num("MAP_PROJECTION_ROTATION")? == 0.);
        let width = find("LINE_SAMPLES")?.parse::<usize>()?;
        let height = find("LINES")?.parse::<usize>()?;
        let pixels = fs::read(path)?;
        ensure!(width > 3 && height > 3 && pixels.len() == 4 * width * height);
        Ok(Self {
            pixels,
            width,
            height,
            scale: num("A_AXIS_RADIUS")? * (std::f64::consts::PI / 180.)
                / (num("MAP_SCALE")? / 1000.),
            sample: num("SAMPLE_PROJECTION_OFFSET")?,
            line: num("LINE_PROJECTION_OFFSET")?,
            longitude: num("CENTER_LONGITUDE")?,
        })
    }

    fn sample(&self, lon: f64, lat: f64) -> Option<f64> {
        let dl = (lon - self.longitude + 180.).rem_euclid(360.) - 180.;
        let x = (self.sample + dl * self.scale * lat.to_radians().cos() - 0.5).round();
        let y = (self.line - lat * self.scale - 0.5).round();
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

fn median(a: &mut [f64]) -> f64 {
    let n = a.len() / 2;
    *a.select_nth_unstable_by(n, f64::total_cmp).1
}

fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        (6..=8).contains(&a.len()) || a.len() == 10,
        "usage: fast-pds-anchor FAST_MAP REFERENCE_IMG INC_IMG OUT_H5 oc|sc|cpr [MIN_INCIDENCE_DEG [FAST_STATES_H5 [FAST_LAW_H5 FAST_GAIN_H5]]]"
    );
    let h = hdf5::File::open(&a[1])?;
    let reference = Map::open(&a[2])?;
    let incidence = Map::open(&a[3])?;
    let min_incidence = a.get(6).map_or(Ok(25.0), |arg| arg.parse::<f64>())?;
    ensure!((0.0..70.0).contains(&min_incidence));
    let cpr = a[5] == "cpr";
    ensure!(matches!(a[5].as_str(), "oc" | "sc" | "cpr"));
    let fast_view = a
        .get(7)
        .map(|path| -> Result<[f64; 3]> {
            let state = hdf5::File::open(path)?;
            let v = read_vec(&state, "mid_frames")?;
            ensure!(!v.is_empty() && v.len() % 36 == 0);
            let sum = v
                .chunks_exact(36)
                .map(|d| {
                    frame::Frame {
                        data: d.try_into().unwrap(),
                    }
                    .view()
                })
                .fold([0.; 3], add);
            Ok(mul(sum, 36. / v.len() as f64))
        })
        .transpose()?;
    let restore = if a.len() == 10 {
        ensure!(!cpr, "the raw CPR reference retains its angular dependence");
        let law = read_vec(&hdf5::File::open(&a[8])?, "parameters")?;
        ensure!(law.len() == 90);
        let gain = hdf5::File::open(&a[9])?;
        let angles = read_vec(&gain, "law_residual_knots_deg")?;
        let residual = read_vec(&gain, "law_residual_db")?;
        ensure!(angles.len() >= 2 && angles.len() == residual.len());
        let at_45 = scatter::law(45., &law);
        Some((law, angles, residual, at_45))
    } else {
        None
    };
    let x0 = read_vec(&h, "x0_km")?[0];
    let y0 = read_vec(&h, "y0_km")?[0];
    let pixel = read_vec(&h, "pixel_km")?[0];
    ensure!(pixel.is_finite() && (0.5..=2.).contains(&pixel));
    let geo = read_vec(&h, "centre_lon_lat_deg")?;
    let (lo, la) = (geo[0].to_radians(), geo[1].to_radians());
    let c = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
    let e = [-lo.sin(), lo.cos(), 0.];
    let n = [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()];
    let ds = h.dataset(
        if cpr {
            "sc_power".to_owned()
        } else {
            format!("{}_power", a[5])
        }
        .as_str(),
    )?;
    let size = ds.shape();
    ensure!(size.len() == 2);
    let map = ds.read_raw::<f32>()?;
    let denominator = if cpr {
        let oc = h.dataset("oc_power")?;
        ensure!(oc.shape() == size);
        Some(oc.read_raw::<f32>()?)
    } else {
        None
    };
    let mut tiles = BTreeMap::<(i32, i32), [f64; 5]>::new();
    for (k, &p) in map.iter().enumerate() {
        let d = denominator.as_ref().map_or(1., |oc| oc[k]);
        if !p.is_finite() || !d.is_finite() {
            continue;
        }
        let x = x0 + (k % size[1]) as f64 * pixel + pixel / 2.;
        let y = y0 + (k / size[1]) as f64 * pixel + pixel / 2.;
        let r2 = (x * x + y * y) / 1737.4_f64.powi(2);
        if r2 >= 2. {
            continue;
        }
        let g = (1. - r2 / 4.).sqrt() / 1737.4;
        let q: [f64; 3] =
            std::array::from_fn(|i| (1. - r2 / 2.) * c[i] + g * (x * e[i] + y * n[i]));
        let lon = q[1].atan2(q[0]).to_degrees();
        let lat = q[2].asin().to_degrees();
        let Some(mut ref_p) = reference.sample(lon, lat) else {
            continue;
        };
        let Some(inc) = incidence.sample(lon, lat).map(f64::to_degrees) else {
            continue;
        };
        if !(min_incidence..=70.0).contains(&inc) {
            continue;
        }
        let mut power = f64::from(p);
        if let Some(view) = fast_view {
            let direction = sub(view, mul(q, 1737.4));
            let mu = direction
                .into_iter()
                .zip(q)
                .map(|(a, b)| a * b)
                .sum::<f64>()
                / norm(direction);
            let fast_inc = mu.clamp(-1., 1.).acos().to_degrees();
            if (fast_inc - inc).abs() > 3. {
                continue;
            }
            if let Some((law, angles, residual, at_45)) = &restore {
                let reference_law = if a[5] == "sc" {
                    inc.to_radians().cos()
                } else {
                    10_f64.powf(
                        (-1.4372 * inc + 0.02545 * inc.powi(2) - 0.000168 * inc.powi(3)) / 10.,
                    )
                };
                ref_p *= reference_law;
                let residual_db = lunar_sar::interp(
                    angles,
                    residual,
                    fast_inc.clamp(angles[0], angles[angles.len() - 1]),
                );
                power *= scatter::law(fast_inc, law) / at_45 * 10_f64.powf(residual_db / 10.);
            }
        }
        let t = tiles
            .entry(((x / 32.).floor() as i32, (y / 32.).floor() as i32))
            .or_default();
        t[0] += power;
        t[1] += ref_p;
        t[2] += inc;
        t[3] += 1.;
        t[4] += f64::from(d);
    }
    let records: Vec<_> = tiles
        .into_iter()
        .filter(|(_, t)| t[3] * pixel * pixel >= 512. && t[0] > 0. && t[4] > 0.)
        .map(|((x, y), [p, r, inc, k, d])| {
            [
                32. * (x as f64 + 0.5),
                32. * (y as f64 + 0.5),
                p / d,
                r / k,
                inc / k,
                k,
            ]
        })
        .collect();
    ensure!(records.len() >= 8, "too few common tiles");
    let ratios: Vec<_> = records
        .iter()
        .map(|t| 10. * (t[3] / t[2]).log10())
        .collect();
    let centre = median(&mut ratios.clone());
    let mad = 1.4826
        * median(
            &mut ratios
                .iter()
                .map(|d| (d - centre).abs())
                .collect::<Vec<_>>(),
        );
    let (mut sx, mut sy, mut aa, mut bb, mut ab) = (0., 0., 0., 0., 0.);
    for v in &records {
        let (p, r) = (v[2].ln(), v[3].ln());
        sx += p;
        sy += r;
        aa += p * p;
        bb += r * r;
        ab += p * r;
    }
    let len = records.len() as f64;
    let corr = (ab - sx * sy / len) / ((aa - sx * sx / len) * (bb - sy * sy / len)).sqrt();
    println!("{} {} common tiles: median reference/FAST {centre:+.3} dB, robust spread {mad:.3} dB, log-power correlation {corr:.3}", a[5],records.len());
    for angle in [25., 35., 45., 55., 65.] {
        let mut values: Vec<_> = records
            .iter()
            .zip(&ratios)
            .filter(|(t, _)| (angle..angle + 10.).contains(&t[4]))
            .map(|(_, v)| *v)
            .collect();
        if !values.is_empty() {
            println!(
                "incidence {angle:.0}–{:.0} deg: {} tiles, median {:+.2} dB",
                angle + 10.,
                values.len(),
                median(&mut values)
            );
        }
    }
    let out = hdf5::File::create_excl(&a[4])?;
    let raw: Vec<_> = records.iter().flatten().copied().collect();
    out.new_dataset::<f64>()
        .shape((records.len(), 6))
        .create("tile_comparison")?
        .write_raw(&raw)?;
    text(&out,"columns","east km, north km, FAST mean power or ratio of mean SC and OC powers, PDS mean sigma0 or mean CPR, PDS incidence degrees, count")?;
    text(&out,"reference","PDS ARCB/NRAO-L-RTLS/GBT-4/5-70CM-V1.0, Level 2. Comparisons are diagnostic; no transfer factor is applied.")?;
    if restore.is_some() {
        text(&out, "angular_convention", "Estimated observed-incidence values after restoring the PDS angular law and the FAST empirical law with its fitted residual. FAST angles from a mean spherical SPICE view.")?;
    }
    if fast_view.is_some() {
        save_vec(&out, "max_incidence_mismatch_deg", &[3.])?;
    }
    save_vec(&out, "incidence_bounds_deg", &[min_incidence, 70.])?;
    save_vec(&out, "ratio_db_summary", &[centre, mad, corr])?;
    Ok(())
}
