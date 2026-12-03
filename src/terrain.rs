//! Immutable, shared, memory-mapped LOLA radial heights: the four LDEM_256 quadrant tiles
//! (256 pixels per degree, about 118 m) when all of them are in the directory, else LDEM_64.
use crate::spice::{mul, norm, V};
use anyhow::{ensure, Result};
use memmap2::Mmap;
use std::{fs::File, path::Path};
pub struct Terrain {
    /// One global map (LDEM_64) or the tiles [north 0-180, north 180-360, south 0-180, south 180-360].
    data: Vec<Mmap>,
    ppd: f64,
    pub label: String,
}
const QUADRANTS: [&str; 4] = ["00n_90n_000_180", "00n_90n_180_360", "90s_00s_000_180", "90s_00s_180_360"];
fn sample(data: &[u8], nx: usize, ny: usize, ppd: f64, lat: f64, lon: f64) -> f64 {
    sample_with(nx, ny, ppd, lat, lon, |row, col| {
        let at = (row * nx + col) * 2;
        i16::from_le_bytes([data[at], data[at + 1]])
    })
}
/// Bilinear radius (km) on a global pixel-registered grid of nx x ny, read through `dn(row, col)`.
fn sample_with(nx: usize, ny: usize, ppd: f64, lat: f64, lon: f64, dn: impl Fn(usize, usize) -> i16) -> f64 {
    let x = lon.rem_euclid(360.) * ppd - 0.5;
    let y = ((90. - lat.clamp(-90., 90.)) * ppd - 0.5).clamp(0., ny as f64 - 1.);
    let ix = x.floor() as i64;
    let iy = y.floor() as usize;
    let fx = x - x.floor();
    let fy = y - iy as f64;
    let mut sum = 0.;
    for (dx, wx) in [(0, 1. - fx), (1, fx)] {
        for (dy, wy) in [(0, 1. - fy), (1, fy)] {
            let col = (ix + dx).rem_euclid(nx as i64) as usize;
            let row = (iy + dy).min(ny - 1);
            sum += wx * wy * dn(row, col) as f64;
        }
    }
    1737.4 + sum * 0.0005
}
impl Terrain {
    pub fn open(dir: &Path) -> Result<Self> {
        let tiles: Vec<_> = QUADRANTS.iter().map(|q| dir.join(format!("ldem_256_{q}.img"))).collect();
        if tiles.iter().all(|t| t.metadata().map(|m| m.len() == 2_123_366_400).unwrap_or(false)) {
            let mut label = String::new();
            for q in QUADRANTS {
                let l = std::fs::read_to_string(dir.join(format!("ldem_256_{q}.lbl")))?;
                for required in ["LSB_INTEGER", "23040", "46080", "SCALING_FACTOR        = 0.5", "1737400.", "256 <pixel/deg>", "MEAN EARTH/POLAR AXIS OF DE421"] {
                    ensure!(l.contains(required), "unsupported terrain label ldem_256_{q}: missing {required}");
                }
                label = l;
            }
            let data = tiles.iter().map(|t| Ok(unsafe { Mmap::map(&File::open(t)?)? })).collect::<Result<Vec<_>>>()?;
            return Ok(Self { data, ppd: 256., label });
        }
        let label = std::fs::read_to_string(dir.join("ldem_64.lbl"))?;
        for required in [
            "LDEM_64",
            "LSB_INTEGER",
            "11520",
            "23040",
            "0.5",
            "1737400.",
            "MEAN EARTH/POLAR AXIS OF DE421",
        ] {
            ensure!(
                label.contains(required),
                "unsupported terrain label: missing {required}"
            );
        }
        let file = File::open(dir.join("ldem_64.img"))?;
        ensure!(file.metadata()?.len() == 530841600, "terrain file length");
        // The downloaded product is published by atomic rename and is immutable while mapped.
        let data = unsafe { Mmap::map(&file)? };
        Ok(Self { data: vec![data], ppd: 64., label })
    }
    pub fn point(&self, xyz: V) -> V {
        let r = norm(xyz);
        let lat = (xyz[2] / r).asin().to_degrees();
        let lon = xyz[1].atan2(xyz[0]).to_degrees();
        let h = if self.data.len() == 1 {
            sample(&self.data[0], 23040, 11520, 64., lat, lon)
        } else {
            let (tx, ty) = (46080, 23040);
            sample_with(2 * tx, 2 * ty, 256., lat, lon, |row, col| {
                let t = &self.data[(row / ty) * 2 + col / tx];
                let at = ((row % ty) * tx + col % tx) * 2;
                i16::from_le_bytes([t[at], t[at + 1]])
            })
        };
        mul(xyz, h / r)
    }
    /// Pixels per degree of the terrain grid in use.
    pub fn pixels_per_degree(&self) -> f64 {
        self.ppd
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pixel_registration_scale_and_longitude_seam() {
        let mut d = vec![];
        for i in 0..8i16 {
            d.extend((i * 2).to_le_bytes());
        }
        assert!((sample(&d, 4, 2, 1. / 90., 45., 45.) - 1737.4).abs() < 1e-12);
        assert!((sample(&d, 4, 2, 1. / 90., 0., 0.) - 1737.4035).abs() < 1e-12);
        for l in [-360., 0., 360.] {
            assert!((sample(&d, 4, 2, 1. / 90., 0., l) - 1737.4035).abs() < 1e-12);
        }
    }
}
