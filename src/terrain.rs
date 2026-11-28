//! Immutable, shared, memory-mapped LOLA LDEM_64 V3.1 radial heights.
use crate::spice::{mul, norm, V};
use anyhow::{ensure, Result};
use memmap2::Mmap;
use std::{fs::File, path::Path};
pub struct Terrain {
    data: Mmap,
    pub label: String,
}
fn sample(data: &[u8], nx: usize, ny: usize, ppd: f64, lat: f64, lon: f64) -> f64 {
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
            let at = (row * nx + col) * 2;
            let dn = i16::from_le_bytes([data[at], data[at + 1]]) as f64;
            sum += wx * wy * dn;
        }
    }
    1737.4 + sum * 0.0005
}
impl Terrain {
    pub fn open(dir: &Path) -> Result<Self> {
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
        Ok(Self { data, label })
    }
    pub fn point(&self, xyz: V) -> V {
        let r = norm(xyz);
        let lat = (xyz[2] / r).asin().to_degrees();
        let lon = xyz[1].atan2(xyz[0]).to_degrees();
        mul(xyz, sample(&self.data, 23040, 11520, 64., lat, lon) / r)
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
