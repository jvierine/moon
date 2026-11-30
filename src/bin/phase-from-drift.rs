//! Combine look-drift Doppler errors from several patches into one common phase correction.
//!
//! phase-from-drift OUT_H5 DRIFT_H5...
//! The per-look Doppler errors are averaged over patches, interpolated linearly between look
//! centres (held constant beyond the first and last), and integrated in time: the correction
//! psi(t) = -2 pi integral df dt is added to every motion-compensated pulse by
//! fft-patch-looks --phase. The mean Doppler error is removed first (unobservable shift).
use anyhow::{ensure, Result};
use lunar_sar::{interp, read_vec, save_vec, text};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: phase-from-drift OUT_H5 DRIFT_H5...");
    let mut centres: Option<Vec<f64>> = None;
    let mut sum: Vec<f64> = Vec::new();
    for p in &a[2..] {
        let h = hdf5::File::open(p)?;
        let t = read_vec(&h, "centre_utc_s")?;
        let df = read_vec(&h, "doppler_error_hz")?;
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
    let n = (a.len() - 2) as f64;
    let mut df: Vec<f64> = sum.iter().map(|v| v / n).collect();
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
    let f = hdf5::File::create(&a[1])?;
    save_vec(&f, "utc_s", &grid)?;
    save_vec(&f, "phase_rad", &phase)?;
    save_vec(&f, "look_centre_utc_s", &t)?;
    save_vec(&f, "doppler_error_hz", &df)?;
    text(&f, "sources", &a[2..].join(", "))?;
    text(&f, "method", "Map drift: mean per-look Doppler error over patches, mean removed, linearly interpolated between look centres and integrated; psi = -2 pi integral df dt.")?;
    for (tc, v) in t.iter().zip(&df) {
        println!("{}  {:8.3} mHz", &lunar_sar::stamp(*tc)[11..19], v * 1e3);
    }
    println!("phase span {:.1} rad", phase.iter().cloned().fold(f64::MIN, f64::max) - phase.iter().cloned().fold(f64::MAX, f64::min));
    Ok(())
}
