//! Score an autofocus injection test.
//!
//! compare-injection INJECTED_H5 RUN_INJECTED_H5 RUN_CLEAN_H5 PERIOD_S...
//! INJECTED_H5 (inject-phase output) holds utc_s and injected_rad. The two runs are
//! autofocus-sharpness outputs (utc_s at block centres, increment_rad) from the injected and the
//! clean prior. The recovered error is r = -(increment_injected - increment_clean); r and the
//! injected error e (interpolated to the block centres) both have their constant and linear
//! trend removed. Prints the overall gain <r,e>/<e,e>, the correlation and the residual rms,
//! and for each period the recovered amplitude ratio and phase lag of that sinusoid.
use anyhow::{ensure, Result};
use lunar_sar::*;

fn detrend(t: &[f64], v: &[f64]) -> Vec<f64> {
    let n = t.len() as f64;
    let (mt, mv) = (t.iter().sum::<f64>() / n, v.iter().sum::<f64>() / n);
    let sxx: f64 = t.iter().map(|x| (x - mt).powi(2)).sum();
    let sxy: f64 = t.iter().zip(v).map(|(x, y)| (x - mt) * (y - mv)).sum();
    let b = sxy / sxx;
    t.iter().zip(v).map(|(x, y)| y - mv - b * (x - mt)).collect()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn interp(t: &[f64], v: &[f64], x: f64) -> f64 {
    let i = t.partition_point(|&s| s < x).clamp(1, t.len() - 1);
    let w = ((x - t[i - 1]) / (t[i] - t[i - 1])).clamp(0., 1.);
    v[i - 1] * (1. - w) + v[i] * w
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 5, "usage: compare-injection INJECTED_H5 RUN_INJECTED_H5 RUN_CLEAN_H5 PERIOD_S...");
    let inj = hdf5::File::open(&a[1])?;
    let (ti, ei) = (read_vec(&inj, "utc_s")?, read_vec(&inj, "injected_rad")?);
    let (r1, r0) = (hdf5::File::open(&a[2])?, hdf5::File::open(&a[3])?);
    let t = read_vec(&r1, "utc_s")?;
    ensure!(t == read_vec(&r0, "utc_s")?, "runs use different block grids");
    let (i1, i0) = (read_vec(&r1, "increment_rad")?, read_vec(&r0, "increment_rad")?);
    let e = detrend(&t, &t.iter().map(|&x| interp(&ti, &ei, x)).collect::<Vec<_>>());
    let r = detrend(&t, &i1.iter().zip(&i0).map(|(a, b)| -(a - b)).collect::<Vec<_>>());
    let gain = dot(&r, &e) / dot(&e, &e);
    let corr = dot(&r, &e) / (dot(&r, &r) * dot(&e, &e)).sqrt();
    let n = t.len() as f64;
    let res = (r.iter().zip(&e).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / n).sqrt();
    println!("injected rms {:.3} rad, recovered rms {:.3} rad", (dot(&e, &e) / n).sqrt(), (dot(&r, &r) / n).sqrt());
    println!("gain {gain:.3}, correlation {corr:.3}, residual rms {res:.3} rad");
    for p in a[4..].iter().map(|s| s.parse::<f64>()).collect::<Result<Vec<_>, _>>()? {
        let w = std::f64::consts::TAU / p;
        let (c, s): (Vec<f64>, Vec<f64>) = t.iter().map(|x| ((w * (x - ti[0])).cos(), (w * (x - ti[0])).sin())).unzip();
        let amp = |v: &[f64]| {
            let (x, y) = (2. * dot(v, &s) / n, 2. * dot(v, &c) / n);
            (x.hypot(y), y.atan2(x))
        };
        let ((ae, pe), (ar, pr)) = (amp(&e), amp(&r));
        println!("period {p:.0} s: injected {ae:.3} rad, recovered {ar:.3} rad (ratio {:.2}), phase lag {:.0} deg", ar / ae, (pr - pe).to_degrees());
    }
    Ok(())
}
