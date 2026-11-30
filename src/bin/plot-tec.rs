//! Plot the slant TEC variation implied by common phase corrections.
//!
//! plot-tec OUTPUT LINEAR_PHASE_H5 NAME=PHASE_H5... [--unwrap]
//! --unwrap brings every block-to-block phase change into (-pi, pi] before integrating: the
//! images depend on the phase only modulo 2 pi per block, so 2 pi slips are unobservable, and
//! one slip is 0.164 TECU at 440 MHz. Jumps larger than 2 rad are listed before unwrapping.
//! The instrumental constant-Doppler ramp (LINEAR_PHASE_H5) is subtracted from each total
//! correction, and a mean and linear trend are removed (unobservable). The correction psi
//! cancels the ionospheric carrier-phase advance 2 pi (2 * 40.3 TEC / (c f)), so
//! delta TEC = -psi / (2 pi * 2 * 40.3e16 / (c f)) in TEC units along the two-way path's
//! line of sight (slant TEC; no mapping to vertical).
use anyhow::{ensure, Result};
use lunar_sar::{interp, read_vec};
use rustplotlib::*;

const FC: f64 = 440e6;
const C: f64 = 299_792_458.;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let unwrap = a.iter().any(|v| v == "--unwrap");
    a.retain(|v| v != "--unwrap");
    ensure!(a.len() >= 4, "usage: plot-tec OUTPUT LINEAR_PHASE_H5 NAME=PHASE_H5...");
    let lin = hdf5::File::open(&a[2])?;
    let (lt, lv) = (read_vec(&lin, "utc_s")?, read_vec(&lin, "phase_rad")?);
    let cycles_per_tecu = 2. * 40.3e16 / (C * FC);
    let mut series = Vec::new();
    let (mut lo, mut hi) = (f64::MAX, f64::MIN);
    let mut t0 = f64::NAN;
    for spec in &a[3..] {
        let (name, path) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected NAME=PATH"))?;
        let h = hdf5::File::open(path)?;
        let t = read_vec(&h, "utc_s")?;
        let mut psi: Vec<f64> = read_vec(&h, "phase_rad")?.iter().zip(&t).map(|(p, &x)| p - interp(&lt, &lv, x)).collect();
        let big: Vec<String> = psi
            .windows(2)
            .zip(&t)
            .filter(|(w, _)| (w[1] - w[0]).abs() > 2.)
            .map(|(w, &x)| format!("{} {:+.2} rad", &lunar_sar::stamp(x)[11..19], w[1] - w[0]))
            .collect();
        println!("{name}: {} block-to-block jumps above 2 rad: {}", big.len(), big.join(", "));
        if unwrap {
            for i in 1..psi.len() {
                let d = psi[i] - psi[i - 1];
                let k = (d / std::f64::consts::TAU).round();
                for v in psi[i..].iter_mut() {
                    *v -= k * std::f64::consts::TAU;
                }
            }
        }
        if t0.is_nan() {
            t0 = (t[0] / 86400.).floor() * 86400.;
        }
        let n = t.len() as f64;
        let (mt, mp) = (t.iter().sum::<f64>() / n, psi.iter().sum::<f64>() / n);
        let slope = t.iter().zip(&psi).map(|(x, y)| (x - mt) * (y - mp)).sum::<f64>() / t.iter().map(|x| (x - mt).powi(2)).sum::<f64>();
        let tec: Vec<[f64; 2]> = t
            .iter()
            .zip(&psi)
            .map(|(&x, &y)| [(x - t0) / 3600., -(y - mp - slope * (x - mt)) / (std::f64::consts::TAU * cycles_per_tecu)])
            .collect();
        for p in &tec {
            lo = lo.min(p[1]);
            hi = hi.max(p[1]);
        }
        series.push((name.to_string(), tec));
    }
    let pad = 0.1 * (hi - lo);
    let (lo, hi) = (lo - pad, hi + pad);
    let x0 = series[0].1[0][0];
    let x1 = series[0].1[series[0].1.len() - 1][0];
    let mut f = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    f.width_mm = 170.;
    f.height_mm = 95.;
    let mut ax = Axes::new([x0, x1], [lo, hi], "Time (UT hours, 27 November 2026)", "Slant TEC variation (TECU)");
    ax.xticks = (x0.ceil() as i32..=x1.floor() as i32).map(|v| v as f64).collect();
    let mut p = Panel::new(Rect::new(20., 22., 140., 58.), ax);
    for (name, pts) in series {
        p.plot(pts, name);
    }
    p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(p);
    f.save(&a[1])?;
    Ok(())
}
