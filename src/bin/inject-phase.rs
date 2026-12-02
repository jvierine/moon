//! Add a known sinusoidal phase error to a focusing phase (autofocus injection test).
//!
//! inject-phase IN_H5 OUT_H5 [AMPLITUDE_RAD PERIOD_S ...] [--doppler-slope A_HZ_PER_S T0_UTC_S]
//! IN_H5 holds utc_s and phase_rad. Each term adds A sin(2 pi (t - t0) / P), t0 the first
//! sample. --doppler-slope adds pi A (t - T0)^2, a Doppler offset A (t - T0) in Hz. The
//! injected error is saved as injected_rad so the autofocus increment estimated from OUT_H5
//! can be compared with its negative.
use anyhow::{ensure, Result};
use lunar_sar::*;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let slope: Option<(f64, f64)> = match a.iter().position(|v| v == "--doppler-slope") {
        Some(i) => {
            let v: Vec<String> = a.drain(i..i + 3).collect();
            Some((v[1].parse()?, v[2].parse()?))
        }
        None => None,
    };
    ensure!(a.len() >= 3 && (a.len() - 3) % 2 == 0 && (a.len() > 3 || slope.is_some()), "usage: inject-phase IN_H5 OUT_H5 [AMPLITUDE_RAD PERIOD_S ...] [--doppler-slope A_HZ_PER_S T0_UTC_S]");
    let h = hdf5::File::open(&a[1])?;
    let (t, phase) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
    let terms: Vec<(f64, f64)> = a[3..].chunks(2).map(|c| Ok((c[0].parse()?, c[1].parse()?))).collect::<Result<_>>()?;
    let inj: Vec<f64> = t
        .iter()
        .map(|&x| {
            terms.iter().map(|(amp, per)| amp * (std::f64::consts::TAU * (x - t[0]) / per).sin()).sum::<f64>()
                + slope.map_or(0., |(sl, t0)| std::f64::consts::PI * sl * (x - t0).powi(2))
        })
        .collect();
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "utc_s", &t)?;
    save_vec(&o, "phase_rad", &phase.iter().zip(&inj).map(|(p, e)| p + e).collect::<Vec<_>>())?;
    save_vec(&o, "injected_rad", &inj)?;
    if let Ok(tec) = read_vec(&h, "tec_tecu") {
        save_vec(&o, "tec_tecu", &tec)?;
    }
    text(&o, "processing", &format!("{} plus injected sinusoids (amplitude rad, period s): {:?}; Doppler slope (Hz/s, t0): {:?}", a[1], terms, slope))?;
    println!("injected {} terms, rms {:.3} rad", terms.len(), (inj.iter().map(|v| v * v).sum::<f64>() / inj.len() as f64).sqrt());
    Ok(())
}
