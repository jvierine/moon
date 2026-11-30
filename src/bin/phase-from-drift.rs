//! Combine look-drift Doppler errors from several patches into one common phase correction.
//!
//! phase-from-drift OUT_H5 [--median] [--base PREVIOUS_PHASE_H5] DRIFT_H5...
//! --median combines patches by the per-look median instead of the mean, and prints each
//! patch's residual from the combined estimate.
//! With --base, the drift was measured on images already corrected by PREVIOUS_PHASE_H5 and
//! the new increment is added to it.
//! The per-look Doppler errors are averaged over patches, interpolated linearly between look
//! centres (held constant beyond the first and last), and integrated in time: the correction
//! psi(t) = -2 pi integral df dt is added to every motion-compensated pulse by
//! fft-patch-looks --phase. The mean Doppler error is removed first (unobservable shift).
use anyhow::{ensure, Result};
use lunar_sar::{interp, read_vec, save_vec, text};

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let median = a.iter().any(|v| v == "--median");
    a.retain(|v| v != "--median");
    ensure!(a.len() >= 3, "usage: phase-from-drift OUT_H5 DRIFT_H5...");
    let (base, inputs) = if a[2] == "--base" {
        ensure!(a.len() >= 5, "--base needs a file and at least one drift file");
        let h = hdf5::File::open(&a[3])?;
        (Some((read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?)), &a[4..])
    } else {
        (None, &a[2..])
    };
    let mut centres: Option<Vec<f64>> = None;
    let mut sum: Vec<f64> = Vec::new();
    let mut each: Vec<Vec<f64>> = Vec::new();
    for p in inputs {
        let h = hdf5::File::open(p)?;
        let t = read_vec(&h, "centre_utc_s")?;
        let df = read_vec(&h, "doppler_error_hz")?;
        each.push(df.clone());
        match &centres {
            None => {
                sum = df.clone();
                centres = Some(t);
            }
            Some(c) => {
                ensure!(c == &t, "{p} has different looks");
                sum.iter_mut().zip(&df).for_each(|(s, v)| *s += v);
            }
        }
    }
    let t = centres.unwrap();
    let n = inputs.len() as f64;
    let mut df: Vec<f64> = if median {
        (0..t.len())
            .map(|k| {
                let mut v: Vec<f64> = each.iter().map(|d| d[k]).collect();
                v.sort_by(f64::total_cmp);
                let m = v.len();
                if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
            })
            .collect()
    } else {
        sum.iter().map(|v| v / n).collect()
    };
    println!("signed residual (mHz) per look; columns are looks");
    for (p, d) in inputs.iter().zip(&each) {
        let name = std::path::Path::new(p).file_stem().map(|s| s.to_string_lossy().replace(".drift", "")).unwrap_or_default();
        let row: Vec<String> = d.iter().zip(&df).map(|(x, y)| format!("{:6.2}", (x - y) * 1e3)).collect();
        println!("{name:>18} {}", row.join(" "));
    }
    for (p, d) in inputs.iter().zip(&each) {
        let rms = (d.iter().zip(&df).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / d.len() as f64).sqrt();
        println!("residual rms {:7.3} mHz  {p}", rms * 1e3);
    }
    let mean = df.iter().sum::<f64>() / df.len() as f64;
    df.iter_mut().for_each(|v| *v -= mean);
    // Integrate on a 1 s grid spanning the observation with half a look of margin.
    let (t0, t1) = (t[0] - 900., t[t.len() - 1] + 900.);
    let grid: Vec<f64> = (0..=((t1 - t0) as usize)).map(|i| t0 + i as f64).collect();
    let mut phase = vec![0.; grid.len()];
    for i in 1..grid.len() {
        let f = |x: f64| interp(&t, &df, x.clamp(t[0], t[t.len() - 1]));
        phase[i] = phase[i - 1] - std::f64::consts::TAU * 0.5 * (f(grid[i - 1]) + f(grid[i]));
    }
    let increment_span = phase.iter().cloned().fold(f64::MIN, f64::max) - phase.iter().cloned().fold(f64::MAX, f64::min);
    if let Some((bt, bv)) = &base {
        for (p, &t) in phase.iter_mut().zip(&grid) {
            *p += interp(bt, bv, t);
        }
    }
    println!("increment span {increment_span:.1} rad");
    let f = hdf5::File::create(&a[1])?;
    save_vec(&f, "utc_s", &grid)?;
    save_vec(&f, "phase_rad", &phase)?;
    save_vec(&f, "look_centre_utc_s", &t)?;
    save_vec(&f, "doppler_error_hz", &df)?;
    text(&f, "sources", &inputs.join(", "))?;
    if base.is_some() {
        text(&f, "base", &a[3])?;
    }
    text(&f, "method", "Map drift: mean per-look Doppler error over patches, mean removed, linearly interpolated between look centres and integrated; psi = -2 pi integral df dt.")?;
    for (tc, v) in t.iter().zip(&df) {
        println!("{}  {:8.3} mHz", &lunar_sar::stamp(*tc)[11..19], v * 1e3);
    }
    println!("phase span {:.1} rad", phase.iter().cloned().fold(f64::MIN, f64::max) - phase.iter().cloned().fold(f64::MAX, f64::min));
    Ok(())
}
