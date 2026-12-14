//! Angular distance to the plane where the bistatic delay-Doppler Jacobian vanishes.
use super::surface::*;
use anyhow::{ensure, Result};
pub(super) fn sine(p: V, a: View, b: View) -> f64 {
    let grad = |v: View| {
        let unit = |u: V| {
            let u = minus(u, p.map(|x| R * x));
            let n = dot(u, u).sqrt();
            u.map(|x| x / n)
        };
        let (t, r) = (unit(v.tx), unit(v.rx));
        std::array::from_fn::<_, 3, _>(|i| t[i] + r[i])
    };
    let u = grad(a);
    let v = grad(b);
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    (dot(p, n).abs() / dot(n, n).sqrt()).clamp(0., 1.)
}
pub(super) struct Response {
    pub distance: Vec<f64>,
    pub db: Vec<f64>,
}
impl Response {
    pub fn load(path: &str) -> Result<Self> {
        let h = hdf5::File::open(path)?;
        let distance = h.dataset("distance_km")?.read_raw()?;
        let db: Vec<f64> = h.dataset("shared_power_correction_db")?.read_raw()?;
        let r = Self { distance, db };
        ensure!(
            r.distance.len() == r.db.len()
                && r.db.len() > 1
                && r.distance[0] == 0.
                && r.db.last() == Some(&0.)
                && r.distance.windows(2).all(|p| p[1] > p[0])
                && r.db.iter().all(|v| v.is_finite())
        );
        Ok(r)
    }
    pub fn at(&self, km: f64) -> f64 {
        if km >= *self.distance.last().unwrap() {
            return 0.;
        }
        lunar_sar::interp(&self.distance, &self.db, km)
    }
}
