//! Per-dwell empirical gain transferred from common terrain and the 70 cm archive.
use super::surface::*;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
#[path = "radiometry.rs"]
mod radiometry;
pub(super) struct Gain {
    transmit: Option<radiometry::Field>,
    centres: Vec<f64>,
    axes: [V; 2],
    coeff: [Vec<f64>; 2],
    relative: Vec<f64>,
    radius: f64,
}
impl Gain {
    pub(super) fn open(base: &str, overlap: &str) -> Result<Self> {
        let h = hdf5::File::open(base)?;
        let centres = read_vec(&h, "boresight_moon_me")?;
        let a = read_vec(&h, "plane_east_north_moon_me")?;
        let coeff = [read_vec(&h, "oc_fit_db")?, read_vec(&h, "sc_fit_db")?];
        let radius = read_vec(&h, "max_offset_km")?[0];
        let relative = hdf5::File::open(overlap)?
            .dataset("relative_gain_db")?
            .read_raw::<f64>()?;
        ensure!(
            centres.len() == 36
                && a.len() == 6
                && coeff.iter().all(|c| c.len() == 16)
                && relative.len() == 48
                && radius > 0.
        );
        Ok(Self {
            transmit: radiometry::Field::load(&h)?,
            centres,
            axes: [tripl(&a), tripl(&a[3..])],
            coeff,
            relative,
            radius,
        })
    }
    pub(super) fn correction(&self, d: usize, p: V) -> ([f64; 2], f64) {
        let diff = minus(p, tripl(&self.centres[3 * d..]));
        let [u, v] = self.axes.map(|a| dot(diff, a) * R / 350.);
        let km = u.hypot(v) * 350.;
        let clip = (self.radius / km).min(1.);
        let (u, v) = (u * clip, v * clip);
        let off = 12 + 2 * (d % 6);
        let prior = self.transmit.as_ref().map_or(0., |f| {
            let (x, y) = xy(p);
            f.at(d, x, y)
        });
        let scale = std::array::from_fn(|ch| {
            let b = &self.coeff[ch];
            let l = &self.relative[24 * ch..];
            let db = prior
                + b[d]
                + b[12] * u * u
                + b[13] * v * v
                + b[14] * 2. * u * v
                + b[15] * (u * u + v * v).powi(2)
                + l[d]
                + l[off] * u
                + l[off + 1] * v;
            10f64.powf(db / 10.)
        });
        (scale, (-0.5 * (km / 280.).powi(2)).exp())
    }
}
