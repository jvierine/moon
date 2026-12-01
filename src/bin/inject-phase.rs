//! Add a known sinusoidal phase error to a focusing phase (autofocus injection test).
//!
//! inject-phase IN_H5 OUT_H5 AMPLITUDE_RAD PERIOD_S [AMPLITUDE_RAD PERIOD_S ...]
//! IN_H5 holds utc_s and phase_rad. Each term adds A sin(2 pi (t - t0) / P), t0 the first
//! sample. The injected error is saved as injected_rad so the autofocus increment estimated
//! from OUT_H5 can be compared with its negative.
use anyhow::{ensure, Result};
use lunar_sar::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 5 && (a.len() - 3) % 2 == 0, "usage: inject-phase IN_H5 OUT_H5 AMPLITUDE_RAD PERIOD_S [...]");
    let h = hdf5::File::open(&a[1])?;
    let (t, phase) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
    let terms: Vec<(f64, f64)> = a[3..].chunks(2).map(|c| Ok((c[0].parse()?, c[1].parse()?))).collect::<Result<_>>()?;
    let inj: Vec<f64> = t
        .iter()
        .map(|&x| terms.iter().map(|(amp, per)| amp * (std::f64::consts::TAU * (x - t[0]) / per).sin()).sum())
        .collect();
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "utc_s", &t)?;
    save_vec(&o, "phase_rad", &phase.iter().zip(&inj).map(|(p, e)| p + e).collect::<Vec<_>>())?;
    save_vec(&o, "injected_rad", &inj)?;
    if let Ok(tec) = read_vec(&h, "tec_tecu") {
        save_vec(&o, "tec_tecu", &tec)?;
    }
    text(&o, "processing", &format!("{} plus injected sinusoids (amplitude rad, period s): {:?}", a[1], terms))?;
    println!("injected {} terms, rms {:.3} rad", terms.len(), (inj.iter().map(|v| v * v).sum::<f64>() / inj.len() as f64).sqrt());
    Ok(())
}
