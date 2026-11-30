//! Write a phase-correction file for a constant Doppler error, optionally added to a base file.
//!
//! linear-phase OUT_H5 DOPPLER_ERROR_HZ [BASE_PHASE_H5]
//! psi(t) = -2 pi df (t - t_mid) on a 1 s grid over the observation (plus the base phase).
use anyhow::{ensure, Result};
use lunar_sar::{interp, read_vec, save_vec, text};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: linear-phase OUT_H5 DOPPLER_ERROR_HZ [BASE_PHASE_H5]");
    let df: f64 = a[2].parse()?;
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6;
    let base = match a.get(3) {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            Some((read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?))
        }
        None => None,
    };
    let grid: Vec<f64> = (0..=14400).map(|i| epoch + i as f64).collect();
    let mid = epoch + 7200.;
    let phase: Vec<f64> = grid
        .iter()
        .map(|&t| -std::f64::consts::TAU * df * (t - mid) + base.as_ref().map_or(0., |(bt, bv)| interp(bt, bv, t)))
        .collect();
    let f = hdf5::File::create(&a[1])?;
    save_vec(&f, "utc_s", &grid)?;
    save_vec(&f, "phase_rad", &phase)?;
    save_vec(&f, "doppler_error_hz", &[df])?;
    text(&f, "method", "Constant Doppler error removed as a linear phase about the observation midpoint.")?;
    Ok(())
}
