//! Low-pass a focusing phase in time.
//!
//! smooth-phase IN_H5 OUT_H5 SECONDS
//! IN_H5 holds utc_s, tec_tecu and phase_rad. The TEC curve is replaced by its centred
//! running mean over SECONDS (shortened symmetrically at the ends), which is the integral of
//! the equally smoothed rate; the phase is recomputed as psi = -2 pi 6.11 rad/TECU * TEC.
use anyhow::{ensure, Result};
use lunar_sar::*;

const KP: f64 = 6.11;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 4, "usage: smooth-phase IN_H5 OUT_H5 SECONDS");
    let h = hdf5::File::open(&a[1])?;
    let (t, tec) = (read_vec(&h, "utc_s")?, read_vec(&h, "tec_tecu")?);
    let width: f64 = a[3].parse()?;
    ensure!(t.len() == tec.len() && t.len() > 2 && width > 0.);
    let dt = t[1] - t[0];
    let half = ((0.5 * width / dt).round() as usize).max(1);
    let n = tec.len();
    let smooth: Vec<f64> = (0..n)
        .map(|i| {
            let k = half.min(i).min(n - 1 - i);
            tec[i - k..=i + k].iter().sum::<f64>() / (2 * k + 1) as f64
        })
        .collect();
    let rms = (tec.iter().zip(&smooth).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / n as f64).sqrt();
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "utc_s", &t)?;
    save_vec(&o, "tec_tecu", &smooth)?;
    save_vec(&o, "phase_rad", &smooth.iter().map(|v| -std::f64::consts::TAU * KP * v).collect::<Vec<_>>())?;
    text(&o, "processing", &format!("Centred running mean of tec_tecu over {:.0} s of {}; phase -2 pi 6.11 rad/TECU * TEC.", (2 * half + 1) as f64 * dt, a[1]))?;
    println!("removed {:.4} TECU rms ({:.2} rad rms of carrier phase)", rms, std::f64::consts::TAU * KP * rms);
    Ok(())
}
