//! Detect bright opposite-hemisphere streaks in individual looks with an oriented matched filter
//! and leave the affected look-cells out of the look average.
//!
//! streak-mask PATCH_H5 OUT_H5 [--z 4] [--length-km 2.5] [--grow 2] [--png PREFIX]
//! PATCH_H5 holds normalized_look_power (looks x n x n). If it also holds leakage_model (a
//! hemi-leak product), the observed looks are taken as the sum of the two.
//!
//! A streak is a look-specific excess: for look k the relative deviation from the other looks,
//! r_k = y_k / mean_{q != k} y_q - 1, removes the terrain (common to all looks). Streaks of one look
//! are nearly parallel, so the dominant orientation of each look is found from the structure tensor
//! of r_k, and r_k is filtered with oriented line detectors within +-20 degrees of it (5 degree
//! steps; short enough, --length-km, to follow streaks that bend at the terrain). Each detector
//! averages along the line and applies a zero-mean cross profile: +1 over the central 3 cells
//! (about the observed 0.5 km streak width) and -1/2 over 3 cells on each side. The response
//! is normalised by its robust standard deviation (speckle), and cells above --z in the best
//! orientation, grown by --grow cells, are flagged. The combined image is the mean of the looks
//! that are not flagged (all looks where fewer than two remain). OUT_H5 holds the per-look mask,
//! the number of looks used and the combined mean; --png writes PREFIX-before.png (plain mean),
//! PREFIX-after.png and PREFIX-mask.png (number of flagged looks).
use anyhow::{ensure, Result};
use lunar_sar::*;

fn threads() -> usize {
    std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8)
}

fn bil(img: &[f64], n: usize, x: f64, y: f64) -> f64 {
    if x < 0. || y < 0. || x >= (n - 1) as f64 || y >= (n - 1) as f64 {
        return f64::NAN;
    }
    let (i, j) = (x as usize, y as usize);
    let (tx, ty) = (x - i as f64, y - j as f64);
    img[j * n + i] * (1. - tx) * (1. - ty) + img[j * n + i + 1] * tx * (1. - ty) + img[(j + 1) * n + i] * (1. - tx) * ty + img[(j + 1) * n + i + 1] * tx * ty
}

/// Oriented line-detector response (along-line mean, then zero-mean cross profile) at angle th.
fn response(r: &[f64], n: usize, th: f64, half_len: usize) -> Vec<f64> {
    let (ux, uy) = (th.cos(), th.sin());
    let (nx, ny) = (-uy, ux);
    let mut along = vec![0.; n * n];
    let rows = n.div_ceil(threads());
    std::thread::scope(|s| {
        for (c, ch) in along.chunks_mut(rows * n).enumerate() {
            s.spawn(move || {
                for (q, v) in ch.iter_mut().enumerate() {
                    let (i, j) = ((c * rows * n + q) % n, (c * rows * n + q) / n);
                    let (mut acc, mut cnt) = (0., 0.);
                    for t in -(half_len as i64)..=half_len as i64 {
                        let g = bil(r, n, i as f64 + t as f64 * ux, j as f64 + t as f64 * uy);
                        if g.is_finite() {
                            acc += g;
                            cnt += 1.;
                        }
                    }
                    *v = if cnt > 0. { acc / cnt } else { f64::NAN };
                }
            });
        }
    });
    let mut out = vec![f64::NAN; n * n];
    let along = &along;
    std::thread::scope(|s| {
        for (c, ch) in out.chunks_mut(rows * n).enumerate() {
            s.spawn(move || {
                for (q, v) in ch.iter_mut().enumerate() {
                    let (i, j) = ((c * rows * n + q) % n, (c * rows * n + q) / n);
                    let mut acc = 0.;
                    let mut good = true;
                    for (o, w) in [(-4., -0.5), (-3., -0.5), (-2., -0.5), (-1., 1.), (0., 1.), (1., 1.), (2., -0.5), (3., -0.5), (4., -0.5)] {
                        let g = bil(along, n, i as f64 + o * nx, j as f64 + o * ny);
                        if !g.is_finite() {
                            good = false;
                            break;
                        }
                        acc += w * g;
                    }
                    if good {
                        *v = acc;
                    }
                }
            });
        }
    });
    out
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let z: f64 = take("--z").map(|s| s.parse()).transpose()?.unwrap_or(4.);
    let len_km: f64 = take("--length-km").map(|s| s.parse()).transpose()?.unwrap_or(2.5);
    let grow: usize = take("--grow").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let png = take("--png");
    ensure!(a.len() == 3, "usage: streak-mask PATCH_H5 OUT_H5 [--z 4] [--length-km 2.5] [--grow 2] [--png PREFIX]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let (looks, n) = (ds.shape()[0], ds.shape()[1]);
    let nn = n * n;
    let mut y = ds.read_raw::<f64>()?;
    if let Ok(m) = h.dataset("leakage_model") {
        for (v, l) in y.iter_mut().zip(m.read_raw::<f32>()?) {
            *v += l as f64;
        }
    }
    let east = read_vec(&h, "east_km")?;
    let d = east[1] - east[0];
    let half_len = ((0.5 * len_km / d).round() as usize).max(1);
    let ok: Vec<bool> = (0..nn).map(|c| (0..looks).all(|k| y[k * nn + c].is_finite() && y[k * nn + c] > 0.)).collect();
    let mut mask = vec![0u8; looks * nn];
    for k in 0..looks {
        let r: Vec<f64> = (0..nn)
            .map(|c| {
                if !ok[c] {
                    return 0.;
                }
                let o = (0..looks).filter(|&q| q != k).map(|q| y[q * nn + c]).sum::<f64>() / (looks - 1) as f64;
                (y[k * nn + c] / o - 1.).clamp(-1., 10.)
            })
            .collect();
        // Dominant orientation (structure tensor of r; the streaks run across the main gradient).
        let (mut jxx, mut jyy, mut jxy) = (0., 0., 0.);
        for j in 1..n - 1 {
            for i in 1..n - 1 {
                let gx = r[j * n + i + 1] - r[j * n + i - 1];
                let gy = r[(j + 1) * n + i] - r[(j - 1) * n + i];
                jxx += gx * gx;
                jyy += gy * gy;
                jxy += gx * gy;
            }
        }
        let th0 = 0.5 * (2. * jxy).atan2(jxx - jyy) + std::f64::consts::FRAC_PI_2;
        let mut best = vec![f64::NEG_INFINITY; nn];
        for da in [-20., -15., -10., -5., 0., 5., 10., 15., 20.] {
            let resp = response(&r, n, th0 + f64::to_radians(da), half_len);
            // Robust scale of this detector over the patch.
            let mut v: Vec<f64> = resp.iter().copied().filter(|x| x.is_finite()).collect();
            v.sort_by(f64::total_cmp);
            let med = v[v.len() / 2];
            let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
            dev.sort_by(f64::total_cmp);
            let sig = 1.4826 * dev[dev.len() / 2];
            for (b, x) in best.iter_mut().zip(&resp) {
                if x.is_finite() {
                    *b = b.max((x - med) / sig);
                }
            }
        }
        let flagged: Vec<usize> = (0..nn).filter(|&c| ok[c] && best[c] > z).collect();
        for &c in &flagged {
            let (i, j) = (c % n, c / n);
            for jj in j.saturating_sub(grow)..(j + grow + 1).min(n) {
                for ii in i.saturating_sub(grow)..(i + grow + 1).min(n) {
                    mask[k * nn + jj * n + ii] = 1;
                }
            }
        }
        let frac = mask[k * nn..(k + 1) * nn].iter().filter(|v| **v > 0).count() as f64 / nn as f64;
        println!("look {}: streak orientation {:.1} deg from east, {:.2} % of cells flagged", k + 1, th0.to_degrees().rem_euclid(180.), 100. * frac);
    }
    let mut used = vec![0u8; nn];
    let mut mean = vec![f64::NAN; nn];
    let mut plain = vec![f64::NAN; nn];
    for c in 0..nn {
        if !ok[c] {
            continue;
        }
        let keep: Vec<usize> = (0..looks).filter(|&k| mask[k * nn + c] == 0).collect();
        let ks: Vec<usize> = if keep.len() >= 2 { keep } else { (0..looks).collect() };
        used[c] = ks.len() as u8;
        mean[c] = ks.iter().map(|&k| y[k * nn + c]).sum::<f64>() / ks.len() as f64;
        plain[c] = (0..looks).map(|k| y[k * nn + c]).sum::<f64>() / looks as f64;
    }
    let f = hdf5::File::create(&a[2])?;
    f.new_dataset::<u8>().shape((looks, n, n)).create("streak_mask")?.write_raw(&mask)?;
    f.new_dataset::<u8>().shape((n, n)).create("looks_averaged")?.write_raw(&used)?;
    f.new_dataset::<f32>().shape((1, n, n)).create("normalized_look_power")?.write_raw(&mean.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    for name in ["east_km", "north_km", "centre_lon_lat_deg", "utc_look_start_end_s"] {
        if let Ok(v) = read_vec(&h, name) {
            save_vec(&f, name, &v)?;
        }
    }
    save_vec(&f, "z_length_km_grow", &[z, len_km, grow as f64])?;
    text(&f, "streak_mask_method", "Per look, relative deviation from the mean of the other looks, filtered with oriented line detectors (+-20 deg of the look's dominant streak orientation; along-line mean, zero-mean 3-cell cross profile); cells above z robust standard deviations, grown by the given number of cells, are left out of the look mean (all looks used where fewer than two remain).")?;
    if let Some(p) = png {
        render(&format!("{p}-before.png"), &plain, &east, None)?;
        render(&format!("{p}-after.png"), &mean, &east, Some(&plain))?;
        let nm: Vec<f64> = (0..nn).map(|c| (0..looks).filter(|&k| mask[k * nn + c] > 0).count() as f64).collect();
        render_lin(&format!("{p}-mask.png"), &nm, &east, looks as f64)?;
    }
    Ok(())
}

fn axes_panel(east: &[f64]) -> (Vec<f64>, rustplotlib::Axes) {
    use rustplotlib::*;
    let n = east.len();
    let d = east[1] - east[0];
    let edges: Vec<f64> = (0..=n).map(|i| east[0] - 0.5 * d + i as f64 * d).collect();
    let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", "North (km)");
    ax.xticks = vec![-50., 0., 50.];
    ax.yticks = vec![-50., 0., 50.];
    (edges, ax)
}

fn render(path: &str, img: &[f64], east: &[f64], range_of: Option<&[f64]>) -> Result<()> {
    use rustplotlib::*;
    let db = |v: &[f64]| -> Vec<f64> { v.iter().map(|v| if v.is_finite() && *v > 0. { 10. * v.log10() } else { f64::NAN }).collect() };
    let shown_db = db(img);
    let mut fin: Vec<f64> = db(range_of.unwrap_or(img)).into_iter().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = shown_db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 128.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let (edges, ax) = axes_panel(east);
    let mut panel = Panel::new(Rect::new(18., 6., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, shown, sc)?));
    fig.panels.push(panel);
    let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(18., 112., 94., 2.), sc, "Power relative to median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}

fn render_lin(path: &str, img: &[f64], east: &[f64], vmax: f64) -> Result<()> {
    use rustplotlib::*;
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 128.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([0., vmax], Normalization::Linear, power_colormap())?);
    let (edges, ax) = axes_panel(east);
    let mut panel = Panel::new(Rect::new(18., 6., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, img.to_vec(), sc)?));
    fig.panels.push(panel);
    let mut bar = Colorbar::new(Rect::new(18., 112., 94., 2.), sc, "Looks flagged".to_string(), (0..=vmax as i32).map(|v| v as f64).collect());
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}
