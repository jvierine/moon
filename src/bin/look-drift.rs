//! Map-drift measurement: shift of each look against the mean of all looks of one patch.
//!
//! look-drift PATCH_H5 [OUT_H5] [--window EAST0 EAST1 NORTH0 NORTH1]
//! --window restricts the correlation to cells inside a box (km from the patch centre), e.g.
//! to keep moving opposite-hemisphere returns out of the measurement.
//! Shifts come from the peak of the dB cross-correlation (+-20 cells, parabolic sub-cell
//! refinement), projected on the look's range axis and its cross-range (Doppler) axis.
//! A cross-range shift s means a Doppler error df = -doppler_rate * s / (2 pi) in the data;
//! a range shift s means a delay error s * range_delay_s_per_km. Shifts are relative to the
//! all-look mean, so a common offset is not observable without ground control.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut window = [f64::MIN, f64::MAX, f64::MIN, f64::MAX];
    if let Some(i) = a.iter().position(|v| v == "--window") {
        ensure!(a.len() >= i + 5, "--window needs four values");
        for k in 0..4 {
            window[k] = a[i + 1 + k].parse()?;
        }
        a.drain(i..i + 5);
    }
    ensure!(a.len() >= 2, "usage: look-drift PATCH_H5 [OUT_H5] [--window E0 E1 N0 N1]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    ensure!(s[2] == n);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let axis = read_vec(&h, "range_axis_east_north")?;
    let rate = read_vec(&h, "doppler_rate_rad_per_km_s")?;
    let delay = read_vec(&h, "range_delay_s_per_km")?;
    let utc = read_vec(&h, "utc_look_start_end_s")?;
    let db: Vec<f64> = p.iter().map(|&v| if v.is_finite() && v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
    let mut reference = vec![0.; n * n];
    for i in 0..n * n {
        let vals: Vec<f64> = (0..looks).map(|k| db[k * n * n + i]).filter(|v| v.is_finite()).collect();
        reference[i] = if vals.len() == looks { vals.iter().sum::<f64>() / looks as f64 } else { f64::NAN };
    }
    let corr = |x: &[f64], dx: i64, dy: i64| -> f64 {
        let (mut c, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0., 0., 0., 0., 0., 0.);
        for j in 20..n as i64 - 20 {
            let yc = east[j as usize];
            if yc < window[2] || yc > window[3] {
                continue;
            }
            for i in 20..n as i64 - 20 {
                let xc = east[i as usize];
                if xc < window[0] || xc > window[1] {
                    continue;
                }
                let u = x[((j + dy) * n as i64 + i + dx) as usize];
                let v = reference[(j * n as i64 + i) as usize];
                if u.is_finite() && v.is_finite() {
                    c += 1.;
                    sx += u;
                    sy += v;
                    sxx += u * u;
                    syy += v * v;
                    sxy += u * v;
                }
            }
        }
        (sxy / c - sx / c * sy / c) / ((sxx / c - (sx / c).powi(2)) * (syy / c - (sy / c).powi(2))).sqrt()
    };
    let mut rows = Vec::new();
    println!("look  centre_utc  shift_e_km  shift_n_km  range_km  cross_km  delay_err_us  doppler_err_mHz  corr");
    for k in 0..looks {
        let x = &db[k * n * n..(k + 1) * n * n];
        let mut best = (0i64, 0i64, f64::MIN);
        for dy in -20..=20 {
            for dx in -20..=20 {
                let c = corr(x, dx, dy);
                if c > best.2 {
                    best = (dx, dy, c);
                }
            }
        }
        let (bx, by, c0) = best;
        let parabola = |m: f64, z: f64, p: f64| {
            let d = m - 2. * z + p;
            if d < 0. { 0.5 * (m - p) / d } else { 0. }
        };
        let fx = parabola(corr(x, bx - 1, by), c0, corr(x, bx + 1, by));
        let fy = parabola(corr(x, bx, by - 1), c0, corr(x, bx, by + 1));
        let (se, sn) = ((bx as f64 + fx) * cell, (by as f64 + fy) * cell);
        let (xh, yh) = ([axis[2 * k], axis[2 * k + 1]], [-axis[2 * k + 1], axis[2 * k]]);
        let (sr, sc) = (se * xh[0] + sn * xh[1], se * yh[0] + sn * yh[1]);
        let dtau = sr * delay[k];
        let df = -rate[k] * sc / std::f64::consts::TAU;
        let tc = 0.5 * (utc[2 * k] + utc[2 * k + 1]);
        println!(
            "{:4}  {}  {:10.3}  {:10.3}  {:8.3}  {:8.3}  {:12.3}  {:15.3}  {:.3}",
            k + 1,
            &lunar_sar::stamp(tc)[11..19],
            se,
            sn,
            sr,
            sc,
            dtau * 1e6,
            df * 1e3,
            c0
        );
        rows.push([tc, se, sn, sr, sc, dtau, df, c0]);
    }
    if let Some(out) = a.get(2) {
        let f = hdf5::File::create(out)?;
        let col = |j: usize| rows.iter().map(|r| r[j]).collect::<Vec<_>>();
        save_vec(&f, "centre_utc_s", &col(0))?;
        save_vec(&f, "shift_east_km", &col(1))?;
        save_vec(&f, "shift_north_km", &col(2))?;
        save_vec(&f, "shift_range_km", &col(3))?;
        save_vec(&f, "shift_cross_km", &col(4))?;
        save_vec(&f, "delay_error_s", &col(5))?;
        save_vec(&f, "doppler_error_hz", &col(6))?;
        save_vec(&f, "correlation", &col(7))?;
    }
    Ok(())
}
