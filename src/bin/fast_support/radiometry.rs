//! Dwell-averaged one-way transmit and propagation corrections in lunar equal-area coordinates.
use anyhow::{ensure, Result};
pub const SIZE: usize = 105;
pub const STEP: f64 = 50.;
pub struct Field {
    pub db: Vec<f32>,
}
impl Field {
    pub fn load(h: &hdf5::File) -> Result<Option<Self>> {
        if !h.link_exists("tx_and_ranges_db") {
            return Ok(None);
        }
        let a = h.dataset("tx_and_ranges_db")?;
        ensure!(a.shape() == [12, SIZE, SIZE]);
        Ok(Some(Self { db: a.read_raw()? }))
    }
    pub fn save(&self, h: &hdf5::File) -> Result<()> {
        h.new_dataset::<f32>()
            .shape((12, SIZE, SIZE))
            .create("tx_and_ranges_db")?
            .write_raw(&self.db)?;
        Ok(())
    }
    pub fn at(&self, d: usize, x: f64, y: f64) -> f64 {
        let u = ((x + 2600.) / STEP).clamp(0., (SIZE - 1) as f64 - 1e-8);
        let v = ((y + 2600.) / STEP).clamp(0., (SIZE - 1) as f64 - 1e-8);
        let i = (d * SIZE + v as usize) * SIZE + u as usize;
        let (a, b) = (u.fract(), v.fract());
        let z = |n| f64::from(self.db[n]);
        (1. - b) * ((1. - a) * z(i) + a * z(i + 1))
            + b * ((1. - a) * z(i + SIZE) + a * z(i + SIZE + 1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn interpolates_within_each_dwell_without_cross_contamination() {
        let db = (0..12 * SIZE * SIZE)
            .map(|k| (1000 * (k / (SIZE * SIZE)) + 2 * (k % SIZE) + 3 * ((k / SIZE) % SIZE)) as f32)
            .collect();
        let f = Field { db };
        assert_eq!(f.at(2, -2575., -2575.), 2002.5);
        assert_eq!(f.at(0, -5000., -5000.), 0.);
    }
}
