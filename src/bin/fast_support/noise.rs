//! Estimate the dwell thermal floor by focusing recorded, disjoint off-echo gates.
use super::surface::*;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::path::Path;
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn grad(p: V, v: View) -> V {
    let sight = |origin| {
        let z = minus(origin, p.map(|q| q * R));
        let length = dot(z, z).sqrt();
        z.map(|x| x / length)
    };
    let r = sight(v.rx);
    let t = sight(v.tx);
    std::array::from_fn(|j| -(r[j] + t[j]) / lunar_sar::LIGHT)
}
pub(super) struct Floor {
    pub level: [f64; 2],
    a: (f64, View),
    b: (f64, View),
    fc: f64,
}
impl Floor {
    pub fn fold_weight(&self, p: V) -> f64 {
        let normal = cross(grad(p, self.a.1), grad(p, self.b.1));
        let sin2 = dot(p, normal).powi(2) / dot(normal, normal).max(1e-80);
        let x = sin2.max(1. / R.powi(2));
        x / (x + (50. / R).powi(2))
    }
    pub fn density(&self, p: V) -> f64 {
        let a = grad(p, self.a.1);
        let b = grad(p, self.b.1);
        dot(p, cross(a, b)).abs() * std::f64::consts::TAU * self.fc / (self.b.0 - self.a.0)
    }
    pub fn new(dir: &Path, views: &[(f64, View)], start: f64, end: f64, fc: f64) -> Result<Self> {
        let mut frames: Vec<_> = views
            .iter()
            .copied()
            .filter(|(t, _)| *t >= start && *t <= end)
            .collect();
        frames.sort_by(|a, b| a.0.total_cmp(&b.0));
        ensure!(frames.len() > 2);
        let mid = frames[frames.len() / 2].1.rx;
        let mut levels = [Vec::new(), Vec::new()];
        for (ch, pol) in ["oc", "sc"].iter().enumerate() {
            for f in std::fs::read_dir(dir.join(pol))? {
                let p = f?.path();
                if !p
                    .file_name()
                    .unwrap()
                    .to_string_lossy()
                    .starts_with("patch-")
                {
                    continue;
                }
                let h = hdf5::File::open(p)?;
                let ll = read_vec(&h, "centre_lon_lat_deg")?;
                let law = read_vec(&h, "scattering_law_parameters")?;
                let rr = super::scatter::law(45., &law);
                let data = read_vec(&h, "normalized_look_power")?;
                let mut sum = 0.;
                let mut n = 0;
                for x in data.into_iter().filter(|v| v.is_finite()) {
                    sum += x;
                    n += 1;
                }
                if n > 100 {
                    levels[ch]
                        .push(sum / n as f64 * restore(direction(ll[0], ll[1]), mid, &law, rr));
                }
            }
            ensure!(
                levels[ch].len() >= 3,
                "insufficient thermal controls at {}",
                dir.display()
            );
        }
        Ok(Self {
            level: levels.each_mut().map(|vals| median(vals)),
            a: frames[0],
            b: *frames.last().unwrap(),
            fc,
        })
    }
}
