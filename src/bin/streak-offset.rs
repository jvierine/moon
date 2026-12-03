//! Where do the modelled opposite-hemisphere streaks land relative to the observed ones?
//!
//! streak-offset LEAK_H5 [--win KM] [--max KM]
//! LEAK_H5 is a hemi-leak product (corrected looks in normalized_look_power and the scaled
//! leakage_model); the observed looks are their sum. For each look k the observed deviation from
//! the look mean, (y_k - ybar) / ybar, is cross-correlated with the modelled deviation,
//! (L_k - Lbar) / ybar, shifted by up to --max km (default 2) in east and north, in windows of
//! --win km (default 24). The streak direction of each look is taken from the structure tensor of
//! the modelled deviation, and the best shift is reported across the streaks (the along-streak
//! component is poorly defined). Prints per look and window: centre, correlation at zero shift,
//! best correlation and the cross-streak shift of the model needed to match the data (km).
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let win: f64 = take("--win").map(|s| s.parse()).transpose()?.unwrap_or(24.);
    let max: f64 = take("--max").map(|s| s.parse()).transpose()?.unwrap_or(2.);
    ensure!(a.len() == 2, "usage: streak-offset LEAK_H5 [--win KM] [--max KM]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let (looks, n) = (ds.shape()[0], ds.shape()[1]);
    let corr = ds.read_raw::<f64>()?;
    let model: Vec<f64> = h.dataset("leakage_model")?.read_raw::<f32>()?.iter().map(|v| *v as f64).collect();
    let east = read_vec(&h, "east_km")?;
    let d = east[1] - east[0];
    let nn = n * n;
    let y: Vec<f64> = corr.iter().zip(&model).map(|(c, m)| c + m).collect();
    let ok: Vec<bool> = (0..nn).map(|c| (0..looks).all(|k| y[k * nn + c].is_finite() && y[k * nn + c] > 0. && model[k * nn + c].is_finite())).collect();
    let ybar: Vec<f64> = (0..nn).map(|c| (0..looks).map(|k| y[k * nn + c]).sum::<f64>() / looks as f64).collect();
    let lbar: Vec<f64> = (0..nn).map(|c| (0..looks).map(|k| model[k * nn + c]).sum::<f64>() / looks as f64).collect();
    let s = (max / d).round() as i64;
    let w = (win / d).round() as usize;
    println!("look  centre_east  centre_north  corr_at_0  best_corr  cross_shift_km  (shift_e, shift_n)  streak_dir_deg");
    let mut summary = vec![Vec::new(); looks];
    for k in 0..looks {
        let obs: Vec<f64> = (0..nn).map(|c| if ok[c] { (y[k * nn + c] - ybar[c]) / ybar[c] } else { 0. }).collect();
        let md: Vec<f64> = (0..nn).map(|c| if ok[c] { (model[k * nn + c] - lbar[c]) / ybar[c] } else { 0. }).collect();
        // Streak direction from the structure tensor of the modelled deviation.
        let (mut jxx, mut jyy, mut jxy) = (0., 0., 0.);
        for j in 1..n - 1 {
            for i in 1..n - 1 {
                let gx = md[j * n + i + 1] - md[j * n + i - 1];
                let gy = md[(j + 1) * n + i] - md[(j - 1) * n + i];
                jxx += gx * gx;
                jyy += gy * gy;
                jxy += gx * gy;
            }
        }
        // Dominant gradient direction is across the streaks.
        let th = 0.5 * (2. * jxy).atan2(jxx - jyy);
        let (nx, ny) = (th.cos(), th.sin());
        let along = (th + std::f64::consts::FRAC_PI_2).to_degrees().rem_euclid(180.);
        let nw = n / w;
        let results: Vec<String> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..nw * nw)
                .map(|q| {
                    let (obs, md, ok, east) = (&obs, &md, &ok, &east);
                    sc.spawn(move || {
                        let (wi, wj) = (q % nw, q / nw);
                        let (i0, j0) = (wi * w, wj * w);
                        let cc = |dx: i64, dy: i64| -> f64 {
                            let (mut xy, mut xx, mut yy) = (0., 0., 0.);
                            for j in j0..j0 + w {
                                for i in i0..i0 + w {
                                    let (si, sj) = (i as i64 - dx, j as i64 - dy);
                                    if si < 0 || sj < 0 || si >= n as i64 || sj >= n as i64 {
                                        continue;
                                    }
                                    let (c, m) = (j * n + i, sj as usize * n + si as usize);
                                    if !ok[c] || !ok[m] {
                                        continue;
                                    }
                                    xy += obs[c] * md[m];
                                    xx += md[m] * md[m];
                                    yy += obs[c] * obs[c];
                                }
                            }
                            if xx > 0. && yy > 0. { xy / (xx * yy).sqrt() } else { f64::NAN }
                        };
                        // Search only across the streaks (1-D), in quarter-cell steps rounded to cells.
                        let c0 = cc(0, 0);
                        let mut best = (c0, 0.);
                        for t in -4 * s..=4 * s {
                            let r = t as f64 * 0.25;
                            let (dx, dy) = ((r * nx).round() as i64, (r * ny).round() as i64);
                            let v = cc(dx, dy);
                            if v > best.0 {
                                best = (v, (dx as f64 * nx + dy as f64 * ny) * d);
                            }
                        }
                        let (ce, cn) = (east[i0 + w / 2], east[j0 + w / 2]);
                        (format!("{:>4}  {:>11.1}  {:>12.1}  {:>9.3}  {:>9.3}  {:>14.3}  ({:+.3}, {:+.3})  {:>6.1}", k + 1, ce, cn, c0, best.0, best.1, best.1 * nx, best.1 * ny, along), best)
                    })
                })
                .collect();
            hs.into_iter()
                .map(|h| {
                    let (line, b) = h.join().unwrap();
                    summary[k].push(b);
                    line
                })
                .collect()
        });
        for l in results {
            println!("{l}");
        }
    }
    println!("summary per look: median cross-streak shift (km) over windows with best correlation > 0.1, and the mean best correlation");
    for (k, v) in summary.iter().enumerate() {
        let mut sh: Vec<f64> = v.iter().filter(|b| b.0 > 0.1).map(|b| b.1).collect();
        sh.sort_by(f64::total_cmp);
        let mc = v.iter().map(|b| b.0).filter(|x| x.is_finite()).sum::<f64>() / v.len() as f64;
        println!("look {}: {} windows, median shift {}, mean best corr {mc:.3}", k + 1, sh.len(), if sh.is_empty() { "-".into() } else { format!("{:+.3}", sh[sh.len() / 2]) }, );
    }
    Ok(())
}
