//! Mid-aperture finite-distance spherical range/Doppler coordinate construction.
use crate::{spice::*, *};
use anyhow::Result;
pub struct DiskGrid {
    pub grid: Vec<f64>,
    pub u: V,
    pub ed: V,
    pub north: V,
    pub ud: V,
    pub d: f64,
    pub dd: f64,
}
fn vector(h: &hdf5::File, k: &str) -> Result<V> {
    let a = read_vec(h, k)?;
    Ok([a[0], a[1], a[2]])
}
impl DiskGrid {
    pub fn read(h: &hdf5::File) -> Result<Self> {
        let dist = read_vec(h, "distance_and_rate_km")?;
        Ok(Self {
            grid: read_vec(h, "grid")?,
            u: vector(h, "observer_unit")?,
            ed: vector(h, "doppler_axis")?,
            north: vector(h, "branch_north")?,
            ud: vector(h, "observer_unit_rate")?,
            d: dist[0],
            dd: dist[1],
        })
    }
    pub fn point(&self, r: f64, f: f64, b: usize) -> Option<V> {
        let radius = 1737.4;
        let range = self.d + r;
        let z = (self.d * self.d + radius * radius - range * range) / (2. * self.d);
        if z < radius * radius / self.d || z > radius {
            return None;
        }
        let base = -2. * 440e6 / LIGHT * self.dd * ((self.d - z) / range - 1.);
        let x = (f - base) / (2. * 440e6 / LIGHT * self.d / range * norm(self.ud));
        let y2 = radius * radius - z * z - x * x;
        if y2 < 0. {
            return None;
        }
        Some(add(
            mul(self.u, z),
            add(
                mul(self.ed, x),
                mul(self.north, y2.sqrt() * if b == 0 { 1. } else { -1. }),
            ),
        ))
    }
    pub fn at(&self, ir: usize, jf: usize, b: usize) -> Option<V> {
        self.point(
            self.grid[2] + ir as f64 * self.grid[3],
            self.grid[4] + jf as f64 * self.grid[5],
            b,
        )
    }
}
