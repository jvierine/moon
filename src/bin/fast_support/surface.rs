//! Kilometre Lambert equal-area grid centred at 0 E, 5 S in MOON_ME.
use super::scatter;
use anyhow::{ensure, Context, Result};
use lunar_sar::read_vec;
use std::path::Path;
pub(super) type V = [f64; 3];
pub(super) const R: f64 = 1737.4;
pub(super) const HALF: i32 = 2600;
pub(super) const N: usize = (2 * HALF) as usize;
pub(super) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn minus(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
pub(super) fn pos(x: f64, y: f64) -> V {
    let (s, c) = (-5f64).to_radians().sin_cos();
    let rr = (x * x + y * y) / (R * R);
    let k = (1. - rr / 4.).max(0.).sqrt() / R;
    [
        (1. - rr / 2.) * c - k * y * s,
        k * x,
        (1. - rr / 2.) * s + k * y * c,
    ]
}
pub(super) fn xy(p: V) -> (f64, f64) {
    let (s, c) = (-5f64).to_radians().sin_cos();
    let k = R * (2. / (1. + c * p[0] + s * p[2])).sqrt();
    (k * p[1], k * (c * p[2] - s * p[0]))
}
pub(super) fn cell(x: f64, y: f64) -> Option<usize> {
    let i = x.floor() as i32 + HALF;
    let j = y.floor() as i32 + HALF;
    ((0..N as i32).contains(&i) && (0..N as i32).contains(&j)).then(|| j as usize * N + i as usize)
}
pub(super) struct Raster {
    pub(super) p: [Vec<f32>; 2],
    pub(super) x: f64,
    pub(super) y: f64,
    pub(super) w: usize,
    pub(super) dx: f64,
}
impl Raster {
    pub(super) fn open(file: &Path, keys: [&str; 2]) -> Result<Self> {
        let h = hdf5::File::open(file).with_context(|| file.display().to_string())?;
        let a = h.dataset(keys[0])?;
        let b = h.dataset(keys[1])?;
        ensure!(a.shape().len() == 2 && a.shape() == b.shape());
        Ok(Self {
            p: [a.read_raw()?, b.read_raw()?],
            w: a.shape()[1],
            x: read_vec(&h, "x0_km")?[0],
            y: read_vec(&h, "y0_km")?[0],
            dx: read_vec(&h, "pixel_km")?[0],
        })
    }
    pub(super) fn coords(&self, i: usize) -> (f64, f64) {
        (
            self.x + (i % self.w) as f64 * self.dx + 0.5 * self.dx,
            self.y + (i / self.w) as f64 * self.dx + 0.5 * self.dx,
        )
    }
    pub(super) fn at(&self, x: f64, y: f64) -> Option<usize> {
        let i = ((x - self.x) / self.dx).floor();
        let j = ((y - self.y) / self.dx).floor();
        (i >= 0. && j >= 0. && i < self.w as f64 && j < (self.p[0].len() / self.w) as f64)
            .then(|| j as usize * self.w + i as usize)
    }
}
#[derive(Clone, Copy)]
pub(super) struct View {
    pub(super) rx: V,
    pub(super) tx: V,
}
pub(super) fn views(h: &hdf5::File) -> Result<Vec<(f64, View)>> {
    let a = read_vec(h, "frames")?;
    let mut out = Vec::new();
    for (i, d) in a.chunks_exact(36).enumerate() {
        let v = |base: usize| {
            std::array::from_fn(|j| {
                (0..3)
                    .map(|k| d[12 + 3 * k + j] * (d[base + k] - d[6 + k]))
                    .sum()
            })
        };
        let t = 600. * (i / 13) as f64
            + 300.
            + 300. * (((i % 13) as f64 + 0.5) * std::f64::consts::PI / 13.).cos();
        out.push((
            t,
            View {
                rx: v(0),
                tx: v(30),
            },
        ));
    }
    Ok(out)
}
pub(super) fn visible(p: V, v: View) -> bool {
    dot(p, v.rx) > R && dot(p, v.tx) > R
}
pub(super) fn restore(p: V, rx: V, law: &[f64], ref45: f64) -> f64 {
    let dir = minus(rx, p.map(|u| u * R));
    let mu = dot(p, dir) / dot(dir, dir).sqrt();
    scatter::law(mu.clamp(-1., 1.).acos().to_degrees(), law) / ref45
}
pub(super) fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    *v.select_nth_unstable_by(n / 2, f64::total_cmp).1
}
pub(super) fn direction(lon: f64, lat: f64) -> V {
    let (s, c) = lat.to_radians().sin_cos();
    let (a, b) = lon.to_radians().sin_cos();
    [c * b, c * a, s]
}
pub(super) fn tripl(a: &[f64]) -> V {
    a[..3].try_into().unwrap()
}
