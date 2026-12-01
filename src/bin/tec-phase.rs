//! Carrier-phase correction from a slant-TEC curve.
//!
//! tec-phase JOINT_H5 OUT_H5 DAY_START_UTC_S [--slow]
//! Reads the joint geometry/TEC product (fast_hours_ut, tec_total_tecu: fitted slow TEC plus
//! the autofocus variation, about the observation midpoint; with --slow only the fitted slow
//! part, tec_hours_ut and tec_slow_tecu) and writes utc_s and phase_rad for
//! fft-patch-looks --phase. The ionosphere advances the two-way carrier phase by
//! 2 pi * 6.11 rad per TECU at 440 MHz; the correction removes it, psi = -2 pi 6.11 dTEC.
use anyhow::{ensure, Result};
use lunar_sar::*;

const KP: f64 = 6.11; // Hz per TECU/s, two-way carrier phase at 440 MHz

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 4 || (a.len() == 5 && a[4] == "--slow"), "usage: tec-phase JOINT_H5 OUT_H5 DAY_START_UTC_S [--slow]");
    let slow = a.len() == 5;
    let h = hdf5::File::open(&a[1])?;
    let day: f64 = a[3].parse()?;
    let hours = read_vec(&h, if slow { "tec_hours_ut" } else { "fast_hours_ut" })?;
    let tec = read_vec(&h, if slow { "tec_slow_tecu" } else { "tec_total_tecu" })?;
    let utc: Vec<f64> = hours.iter().map(|x| day + x * 3600.).collect();
    let phase: Vec<f64> = tec.iter().map(|t| -std::f64::consts::TAU * KP * t).collect();
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "utc_s", &utc)?;
    save_vec(&o, "phase_rad", &phase)?;
    save_vec(&o, "tec_tecu", &tec)?;
    text(&o, "content", if slow { "slow fit only" } else { "slow fit plus autofocus variation" })?;
    text(&o, "processing", "Correction phase psi = -2 pi * 6.11 rad/TECU * dTEC(t); dTEC is the joint leading-edge/LROC slow fit (c_f = 0) plus the point-target autofocus variation with its quadratic removed.")?;
    println!("{} samples, TEC {:.2} to {:.2} TECU", tec.len(), tec.iter().cloned().fold(f64::MAX, f64::min), tec.iter().cloned().fold(f64::MIN, f64::max));
    Ok(())
}
