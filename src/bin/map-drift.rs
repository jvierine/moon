//! Map-drift autofocus: the slow common Doppler error from look-to-look misregistration.
//!
//! map-drift measure OUT_H5 SECTOR_STATES_H5 PATCH_H5...
//!   For every patch and look, the shift of the look against the mean of the other looks
//!   (cross-correlation of lightly smoothed dB images, sub-cell peak) is split into the look's
//!   range and Doppler directions at the patch centre. Saves doppler_shift_km, range_shift_km,
//!   gradient_hz_per_km (Doppler change per km, from the patch's doppler_rate), quality (peak
//!   over correlation rms), look_mid_utc_s and centres, as [patch x look] arrays.
//! map-drift calibrate BASE_H5 INJECTED_H5 SLOPE_HZ_PER_S T0_UTC_S
//!   BASE and INJECTED are measurements of the same patches imaged with a prior phase and with
//!   the prior plus pi * SLOPE * (t - T0)^2 (an added Doppler a (t - T0)). Regresses the change
//!   of Doppler-direction shift on the added Doppler (in km, via each patch's gradient) and
//!   prints the factor c in shift = c * f_added / gradient (expected about +1 or -1).
//! map-drift fit OUT_PHASE_H5 PRIOR_PHASE_H5 C MEASURE_H5... [--knot-s K] [--lambda L]
//!   [--min-quality Q] [--carrier-hz F]
//!   Measure files may cover different looks (one file per beam-field dwell of a session that
//!   hops between fields): looks are merged by mid-time and each file has its own unknown offset.
//!   The added Doppler that cancels each look's shift is f = -shift * gradient / c; its
//!   median over patches per look is fitted by a piecewise-linear f(t) with knots every K s
//!   (default 1200), averaged over each look's Hann window, with a second-difference penalty L
//!   (default 1e-2). The correction phase 2 pi * integral f dt (mean removed) is added to the
//!   prior. Relative shifts do not see a constant Doppler error, so f has zero mean. tec_tecu is
//!   the phase as one-way slant TEC at carrier F (default 440 MHz).
//! map-drift fit-lroc OUT_PHASE_H5 PRIOR_PHASE_H5 PATCH_H5=SHIFTS_H5... [--knot-s K] [--lambda L]
//!   [--min-ncc R] [--max-shift-km S] [--carrier-hz F]
//!   Absolute version: SHIFTS are register-lroc products of the patches. The Doppler error of a
//!   look is df = -doppler_rate * shift_cross / (2 pi); the added Doppler -df, median over the
//!   patches that pass the registration cut, is fitted as above (default knots 900 s, L 1e-5),
//!   except that the LROC map is a fixed reference: the constant Doppler is observed and kept.
//!   The carrier defaults to the patch products' carrier_hz.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    *,
};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

/// Unit east/north directions of increasing delay and Doppler at the patch centre per look.
fn directions(path: &Path, centre: &[f64], utc: &[f64]) -> Result<Vec<([f64; 2], [f64; 2])>> {
    let g = hdf5::File::open(path)?;
    let raw = read_vec(&g, "frames")?;
    let exp = Experiment::open(path.parent().unwrap_or(Path::new(".")))?;
    frame::set_ipp(exp.ipp_s);
    let nb = exp.blocks();
    ensure!(raw.len() == nb * 13 * 36, "unexpected frame cache shape");
    let epoch = exp.epoch;
    let (lon, lat) = (centre[0].to_radians(), centre[1].to_radians());
    let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
    let east = [-lon.sin(), lon.cos(), 0.];
    let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
    let at = |b: [f64; 3]| -> [f64; 3] { [0, 1, 2].map(|k| R * up[k] + b[k]) };
    let points = [up.map(|u| R * u), at(east), at(north)];
    let mut out = Vec::new();
    for w in utc.chunks_exact(2) {
        let t = 0.5 * (w[0] + w[1]) - epoch;
        let block = ((t / 600.) as usize).min(nb - 1);
        let x = ((t - 600. * block as f64 - 300.) / 300.).clamp(-1., 1.);
        let frames: Vec<_> = raw[block * 13 * 36..(block + 1) * 13 * 36].chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
        let delays: Vec<[f64; 3]> = frames.iter().map(|f| points.map(|p| f.delay(p))).collect();
        let gradient = |axis: usize| {
            let c = fit(&delays.iter().map(|d| d[axis] - d[0]).collect::<Vec<_>>());
            let h = 1e-3;
            (eval(&c, x), (eval(&c, x + h) - eval(&c, x - h)) / (2. * h))
        };
        let ((re, de), (rn, dn)) = (gradient(1), gradient(2));
        let unit = |v: [f64; 2]| {
            let n = v[0].hypot(v[1]);
            [v[0] / n, v[1] / n]
        };
        out.push((unit([re, rn]), unit([-de, -dn])));
    }
    Ok(out)
}

fn smooth(a: &[f64], n: usize) -> Vec<f64> {
    let k: Vec<f64> = (-4..=4).map(|i: i32| (-0.5 * (i as f64 / 1.5).powi(2)).exp()).collect();
    let s: f64 = k.iter().sum();
    let pass = |src: &[f64], stride: usize, step: usize| -> Vec<f64> {
        let mut out = vec![0.; n * n];
        for line in 0..n {
            for i in 0..n {
                let mut v = 0.;
                for (j, w) in k.iter().enumerate() {
                    let ii = i as i64 + j as i64 - 4;
                    if (0..n as i64).contains(&ii) {
                        v += w * src[line * stride + ii as usize * step];
                    }
                }
                out[line * stride + i * step] = v / s;
            }
        }
        out
    };
    pass(&pass(a, n, 1), 1, n)
}

fn fft2(planner: &mut FftPlanner<f64>, a: &mut [C], n: usize, inverse: bool) {
    let f = if inverse { planner.plan_fft_inverse(n) } else { planner.plan_fft_forward(n) };
    for row in a.chunks_exact_mut(n) {
        f.process(row);
    }
    let mut col = vec![C::default(); n];
    for x in 0..n {
        for y in 0..n {
            col[y] = a[y * n + x];
        }
        f.process(&mut col);
        for y in 0..n {
            a[y * n + x] = col[y];
        }
    }
}

/// Shift (cells, east and north) of a relative to b, with peak quality.
fn shift(planner: &mut FftPlanner<f64>, a: &[f64], b: &[f64], n: usize) -> (f64, f64, f64) {
    let mut fa: Vec<C> = a.iter().map(|&v| C::new(v, 0.)).collect();
    let mut fb: Vec<C> = b.iter().map(|&v| C::new(v, 0.)).collect();
    fft2(planner, &mut fa, n, false);
    fft2(planner, &mut fb, n, false);
    let mut c: Vec<C> = fa.iter().zip(&fb).map(|(x, y)| x * y.conj()).collect();
    fft2(planner, &mut c, n, true);
    let c: Vec<f64> = c.iter().map(|z| z.re).collect();
    let (mut best, mut bi) = (f64::MIN, 0);
    for (i, &v) in c.iter().enumerate() {
        if v > best {
            best = v;
            bi = i;
        }
    }
    let (py, px) = (bi / n, bi % n);
    let at = |y: i64, x: i64| c[(y.rem_euclid(n as i64) as usize) * n + x.rem_euclid(n as i64) as usize];
    let par = |m: f64, z: f64, p: f64| {
        let d = m - 2. * z + p;
        if d == 0. { 0. } else { 0.5 * (m - p) / d }
    };
    let (y, x) = (py as i64, px as i64);
    let dy = par(at(y - 1, x), at(y, x), at(y + 1, x));
    let dx = par(at(y, x - 1), at(y, x), at(y, x + 1));
    let wrap = |v: i64| if v > n as i64 / 2 { v - n as i64 } else { v };
    let rms = (c.iter().map(|v| v * v).sum::<f64>() / c.len() as f64).sqrt();
    (wrap(x) as f64 + dx, wrap(y) as f64 + dy, best / rms)
}

fn measure(a: &[String]) -> Result<()> {
    ensure!(a.len() >= 5, "usage: map-drift measure OUT_H5 SECTOR_STATES_H5 PATCH_H5...");
    let mut planner = FftPlanner::new();
    let (mut ds, mut rs, mut gr, mut qu, mut cen) = (vec![], vec![], vec![], vec![], vec![]);
    let mut mid0: Option<Vec<f64>> = None;
    for path in &a[4..] {
        let h = hdf5::File::open(path)?;
        let d = h.dataset("normalized_look_power")?;
        let s = d.shape();
        let (looks, n) = (s[0], s[1]);
        ensure!(s[2] == n, "square patches only");
        let p = d.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let cell = east[1] - east[0];
        let centre = read_vec(&h, "centre_lon_lat_deg")?;
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let rate = read_vec(&h, "doppler_rate_rad_per_km_s")?;
        let dirs = directions(Path::new(&a[3]), &centre, &utc)?;
        let mid: Vec<f64> = utc.chunks_exact(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        match &mid0 {
            Some(m) => ensure!(m == &mid, "{path}: looks differ from the first patch"),
            None => mid0 = Some(mid),
        }
        let ok: Vec<bool> = (0..n * n).map(|i| (0..looks).all(|k| { let v = p[k * n * n + i]; v.is_finite() && v > 0. })).collect();
        let db: Vec<Vec<f64>> = (0..looks)
            .map(|k| {
                let v: Vec<f64> = (0..n * n).map(|i| if ok[i] { 10. * p[k * n * n + i].log10() } else { 0. }).collect();
                let m = v.iter().zip(&ok).filter(|(_, o)| **o).map(|(x, _)| x).sum::<f64>() / ok.iter().filter(|o| **o).count().max(1) as f64;
                smooth(&v.iter().zip(&ok).map(|(x, o)| if *o { x - m } else { 0. }).collect::<Vec<_>>(), n)
            })
            .collect();
        for k in 0..looks {
            let others: Vec<f64> = (0..n * n).map(|i| (0..looks).filter(|&j| j != k).map(|j| db[j][i]).sum::<f64>() / (looks - 1) as f64).collect();
            let (sx, sy, q) = shift(&mut planner, &db[k], &others, n);
            let (sx, sy) = (sx * cell, sy * cell);
            let (r, dd) = dirs[k];
            // s = alpha r + beta d.
            let det = r[0] * dd[1] - r[1] * dd[0];
            let alpha = (sx * dd[1] - sy * dd[0]) / det;
            let beta = (r[0] * sy - r[1] * sx) / det;
            rs.push(alpha);
            ds.push(beta);
            gr.push(rate[k].abs() / std::f64::consts::TAU);
            qu.push(q);
        }
        cen.extend_from_slice(&centre[..2]);
        println!("{path}: Doppler shifts {}", ds[ds.len() - looks..].iter().map(|v| format!("{v:+.2}")).collect::<Vec<_>>().join(" "));
    }
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "doppler_shift_km", &ds)?;
    save_vec(&f, "range_shift_km", &rs)?;
    save_vec(&f, "gradient_hz_per_km", &gr)?;
    save_vec(&f, "quality", &qu)?;
    save_vec(&f, "look_mid_utc_s", mid0.as_deref().unwrap_or(&[]))?;
    save_vec(&f, "centre_lon_lat_deg", &cen)?;
    text(&f, "method", "Per patch and look: shift against the mean of the other looks from the cross-correlation of smoothed dB images, split into the look's range and Doppler directions at the patch centre. Arrays are [patch x look].")?;
    Ok(())
}

fn load(path: &str) -> Result<(usize, usize, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let h = hdf5::File::open(path)?;
    let mid = read_vec(&h, "look_mid_utc_s")?;
    let ds = read_vec(&h, "doppler_shift_km")?;
    let looks = mid.len();
    Ok((ds.len() / looks, looks, mid, ds, read_vec(&h, "gradient_hz_per_km")?, read_vec(&h, "quality")?))
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

/// Hann-weighted mean of g over look k (looks of length len, centred on mid).
fn look_mean(g: impl Fn(f64) -> f64, mid: f64, len: f64) -> f64 {
    let m = 200;
    let (mut s, mut w) = (0., 0.);
    for i in 0..m {
        let u = (i as f64 + 0.5) / m as f64;
        let h = 0.5 - 0.5 * (std::f64::consts::TAU * u).cos();
        s += h * g(mid + (u - 0.5) * len);
        w += h;
    }
    s / w
}

fn calibrate(a: &[String]) -> Result<()> {
    ensure!(a.len() == 6, "usage: map-drift calibrate BASE_H5 INJECTED_H5 SLOPE_HZ_PER_S T0_UTC_S");
    let (np, looks, mid, d0, g, _) = load(&a[2])?;
    let (np1, _, mid1, d1, _, _) = load(&a[3])?;
    ensure!(np == np1 && mid == mid1, "measurements do not match");
    let (slope, t0): (f64, f64) = (a[4].parse()?, a[5].parse()?);
    let len = 2. * (mid[1] - mid[0]);
    let fk: Vec<f64> = mid.iter().map(|&m| look_mean(|t| slope * (t - t0), m, len)).collect();
    let (mut sxy, mut sxx) = (0., 0.);
    for p in 0..np {
        // Relative measurement: compare against the mean over the other looks.
        let x: Vec<f64> = (0..looks).map(|k| fk[k] / g[p * looks + k]).collect();
        let xm: Vec<f64> = (0..looks).map(|k| x[k] - (0..looks).filter(|&j| j != k).map(|j| x[j]).sum::<f64>() / (looks - 1) as f64).collect();
        for k in 0..looks {
            let y = d1[p * looks + k] - d0[p * looks + k];
            sxy += xm[k] * y;
            sxx += xm[k] * xm[k];
        }
    }
    let c = sxy / sxx;
    let mut res = 0.;
    for p in 0..np {
        let x: Vec<f64> = (0..looks).map(|k| fk[k] / g[p * looks + k]).collect();
        for k in 0..looks {
            let xm = x[k] - (0..looks).filter(|&j| j != k).map(|j| x[j]).sum::<f64>() / (looks - 1) as f64;
            res += (d1[p * looks + k] - d0[p * looks + k] - c * xm).powi(2);
        }
    }
    println!("added Doppler {:.2} to {:.2} mHz over the looks", 1e3 * fk[0], 1e3 * fk[looks - 1]);
    println!("calibration factor c = {c:.3} (shift = c * f_added / gradient), residual rms {:.3} km", (res / (np * looks) as f64).sqrt());
    Ok(())
}

fn fit_drift(a: &[String]) -> Result<()> {
    let mut a = a.to_vec();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let knot_s: f64 = take("--knot-s").map(|s| s.parse()).transpose()?.unwrap_or(1200.);
    let lambda: f64 = take("--lambda").map(|s| s.parse()).transpose()?.unwrap_or(1e-2);
    let min_q: f64 = take("--min-quality").map(|s| s.parse()).transpose()?.unwrap_or(0.);
    let carrier: f64 = take("--carrier-hz").map(|s| s.parse()).transpose()?.unwrap_or(440e6);
    // Two-way carrier phase advance per TECU: 2 * 40.3e16 / (c f) cycles (6.11 at 440 MHz).
    let cycles_per_tecu = 2. * 40.3e16 / (LIGHT * 1e3 * carrier);
    ensure!(a.len() >= 6, "usage: map-drift fit OUT_PHASE_H5 PRIOR_PHASE_H5 C MEASURE_H5... [--knot-s K] [--lambda L] [--min-quality Q] [--carrier-hz F]");
    let c: f64 = a[4].parse()?;
    // Per look: added Doppler that cancels each patch's shift; median over patches.
    // Per look: added Doppler that cancels each patch's shift; median over patches. Measure
    // files may cover different looks (one file per beam-field dwell); looks are merged by
    // mid-time and every file is its own group with its own unknown reference offset.
    let mut per_look: Vec<Vec<f64>> = Vec::new();
    let mut mid: Vec<f64> = Vec::new();
    let mut groups: Vec<usize> = Vec::new();
    let mut len = f64::NAN;
    for (gi, path) in a[5..].iter().enumerate() {
        let (np, looks, m, d, g, q) = load(path)?;
        if looks > 1 {
            let l = 2. * (m[1] - m[0]);
            ensure!(len.is_nan() || (l - len).abs() < 1e-3, "{path}: different look length");
            len = l;
        }
        let idx: Vec<usize> = m.iter().map(|&t| look_slot(&mut mid, &mut per_look, &mut groups, t, gi)).collect();
        // The quality cut is applied per look: a patch drops out only of the looks it fails.
        for p in 0..np {
            for k in 0..looks {
                if q[p * looks + k] >= min_q {
                    per_look[idx[k]].push(-d[p * looks + k] * g[p * looks + k] / c);
                }
            }
        }
    }
    ensure!(len.is_finite(), "need at least two looks in one measure file");
    let (per_look, mid, groups) = sort_looks(per_look, mid, groups);
    let source = format!("the added Doppler that cancels the Doppler-direction shift against the stack of the other looks (calibration factor {c}, quality at least {min_q})");
    fit_core(per_look, &mid, &groups, len, knot_s, lambda, cycles_per_tecu, &a[3], &a[2], &source, false)
}

/// Fit a smooth added Doppler to per-look samples (one Vec per look; looks with fewer than 3
/// samples are ignored), integrate it to a phase and add it to the prior phase. With `absolute`
/// (LROC registration against a fixed external map) a constant Doppler error is observable: no
/// free common offset is fitted and the mean Doppler is kept. Otherwise (relative shifts) the
/// constant is unobservable and removed.
#[allow(clippy::too_many_arguments)]
fn fit_core(per_look: Vec<Vec<f64>>, mid: &[f64], groups: &[usize], len: f64, knot_s: f64, lambda: f64, cycles_per_tecu: f64, prior_path: &str, out_path: &str, source: &str, absolute: bool) -> Result<()> {
    let looks = mid.len();
    // Looks with fewer than 3 patches passing the quality cut carry no weight.
    let usable: Vec<bool> = per_look.iter().map(|v| v.len() >= 3).collect();
    let used = per_look.iter().filter(|v| v.len() >= 3).map(|v| v.len()).min().unwrap_or(0);
    ensure!(usable.iter().filter(|&&u| u).count() >= 3, "fewer than 3 looks have 3 patches passing the quality cut");
    let fk: Vec<f64> = per_look.iter().map(|v| if v.len() >= 3 { median(v.clone()) } else { f64::NAN }).collect();
    let mad: Vec<f64> = per_look.iter().zip(&fk).map(|(v, m)| if v.len() >= 3 { 1.4826 * median(v.iter().map(|x| (x - m).abs()).collect()) / (v.len() as f64).sqrt() } else { f64::NAN }).collect();
    // The reference image each look is correlated against is dominated by the sharp, well-focused
    // looks: a smeared, displaced look adds only a weak side lobe rather than moving the peak. Each
    // measurement is therefore modelled as the look's own Hann-mean added Doppler plus one common
    // unknown constant (the reference's own offset), not as a difference from the mean of the others.
    let (t_lo, t_hi) = (mid[0] - 0.5 * len, mid[looks - 1] + 0.5 * len);
    let nk = ((t_hi - t_lo) / knot_s).ceil() as usize + 1;
    let hat = |j: usize, t: f64| (1. - ((t - t_lo) / knot_s - j as f64).abs()).max(0.);
    let ngroups = groups.iter().copied().max().unwrap_or(0) + 1;
    let nu = if absolute { nk } else { nk + ngroups };
    let mut rel = vec![0.; looks * nu];
    for k in 0..looks {
        for j in 0..nk {
            rel[k * nu + j] = look_mean(|t| hat(j, t), mid[k], len);
        }
        if !absolute {
            rel[k * nu + nk + groups[k]] = 1.;
        }
    }
    // Normal equations with a second-difference penalty on the knots and a small ridge.
    // Formal per-look errors understate the real ones (overlapping looks, blurred reference
    // stack): add a systematic floor of 0.05 mHz.
    let w: Vec<f64> = mad.iter().map(|s| if s.is_finite() { 1. / (s * s + 2.5e-9) } else { 0. }).collect();
    let wmax = w.iter().cloned().fold(0., f64::max);
    let mut ata = vec![0.; nu * nu];
    let mut atb = vec![0.; nu];
    for k in 0..looks {
        if w[k] == 0. {
            continue;
        }
        let wk = w[k] / wmax;
        for i in 0..nu {
            atb[i] += wk * rel[k * nu + i] * fk[k];
            for j in 0..nu {
                ata[i * nu + j] += wk * rel[k * nu + i] * rel[k * nu + j];
            }
        }
    }
    for i in 1..nk.saturating_sub(1) {
        let row = [(i - 1, 1.), (i, -2.), (i + 1, 1.)];
        for &(a1, v1) in &row {
            for &(a2, v2) in &row {
                ata[a1 * nu + a2] += lambda * v1 * v2;
            }
        }
    }
    for i in 0..nu {
        ata[i * nu + i] += 1e-6;
    }
    let xu = solve(ata, atb, nu)?;
    let fitted: Vec<f64> = (0..looks).map(|k| (0..nu).map(|j| rel[k * nu + j] * xu[j]).sum()).collect();
    let x = xu[..nk].to_vec();
    println!("{used} patches; per look added Doppler (mHz): measured median +- error / fitted");
    for k in 0..looks {
        println!("  look {:2}: {:+.3} +- {:.3} / {:+.3}", k + 1, 1e3 * fk[k], 1e3 * mad[k], 1e3 * fitted[k]);
    }
    // Remove the mean of f over the span (unobservable), then integrate to a phase.
    let f_of = |t: f64| (0..nk).map(|j| hat(j, t.clamp(t_lo, t_hi)) * x[j]).sum::<f64>();
    let nmean = 2000;
    let fmean = if absolute { 0. } else { (0..nmean).map(|i| f_of(t_lo + (i as f64 + 0.5) / nmean as f64 * (t_hi - t_lo))).sum::<f64>() / nmean as f64 };
    let h = hdf5::File::open(prior_path)?;
    let (t, prior) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
    let mut add = vec![0.; t.len()];
    for i in 1..t.len() {
        let fa = f_of(t[i - 1]) - fmean;
        let fb = f_of(t[i]) - fmean;
        add[i] = add[i - 1] + std::f64::consts::TAU * 0.5 * (fa + fb) * (t[i] - t[i - 1]);
    }
    let am = add.iter().sum::<f64>() / add.len() as f64;
    add.iter_mut().for_each(|v| *v -= am);
    let total: Vec<f64> = prior.iter().zip(&add).map(|(p, q)| p + q).collect();
    let o = hdf5::File::create(out_path)?;
    save_vec(&o, "utc_s", &t)?;
    save_vec(&o, "phase_rad", &total)?;
    save_vec(&o, "tec_tecu", &total.iter().map(|p| -p / (std::f64::consts::TAU * cycles_per_tecu)).collect::<Vec<_>>())?;
    save_vec(&o, "map_drift_phase_rad", &add)?;
    save_vec(&o, "look_mid_utc_s", &mid)?;
    save_vec(&o, "look_added_doppler_hz", &fk)?;
    save_vec(&o, "look_added_doppler_error_hz", &mad)?;
    save_vec(&o, "knot_doppler_hz", &x.iter().map(|v| v - fmean).collect::<Vec<_>>())?;
    text(&o, "processing", &format!("{prior_path} plus a correction: piecewise-linear Doppler with {knot_s:.0} s knots{}, fitted (second-difference penalty {lambda}) to the per-look median over at least {used} patches of {source}, integrated to phase{}.", if absolute { String::new() } else if ngroups > 1 { format!(" plus one offset per each of {ngroups} look groups") } else { " plus one common offset".to_string() }, if absolute { " (constant Doppler kept: the reference is absolute)" } else { " (mean Doppler removed: unobservable)" }))?;
    let span = add.iter().cloned().fold(f64::MIN, f64::max) - add.iter().cloned().fold(f64::MAX, f64::min);
    println!("added phase span {span:.2} rad");
    Ok(())
}

/// Absolute per-look Doppler errors from LROC registration of many patches: for each look the
/// Doppler error is df = -doppler_rate * shift_cross / (2 pi) (as in bias-from-lroc); the added
/// Doppler that cancels it is -df. Looks whose registration peak is weak or at the search limit
/// are dropped per patch.
fn fit_lroc(a: &[String]) -> Result<()> {
    let mut a = a.to_vec();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let knot_s: f64 = take("--knot-s").map(|s| s.parse()).transpose()?.unwrap_or(900.);
    let lambda: f64 = take("--lambda").map(|s| s.parse()).transpose()?.unwrap_or(1e-5);
    let min_ncc: f64 = take("--min-ncc").map(|s| s.parse()).transpose()?.unwrap_or(0.1);
    let max_km: f64 = take("--max-shift-km").map(|s| s.parse()).transpose()?.unwrap_or(f64::INFINITY);
    let carrier_opt: Option<f64> = take("--carrier-hz").map(|s| s.parse()).transpose()?;
    ensure!(a.len() >= 5, "usage: map-drift fit-lroc OUT_PHASE_H5 PRIOR_PHASE_H5 PATCH_H5=SHIFTS_H5... [--knot-s K] [--lambda L] [--min-ncc R] [--max-shift-km S] [--carrier-hz F]");
    let mut per_look: Vec<Vec<f64>> = Vec::new();
    let mut mid: Vec<f64> = Vec::new();
    let mut groups: Vec<usize> = Vec::new();
    let mut len = f64::NAN;
    for spec in &a[4..] {
        let (patch, shifts) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected PATCH=SHIFTS, got {spec}"))?;
        let p = hdf5::File::open(patch)?;
        let s = hdf5::File::open(shifts)?;
        let se = read_vec(&p, "utc_look_start_end_s")?;
        let m: Vec<f64> = se.chunks(2).map(|v| 0.5 * (v[0] + v[1])).collect();
        let l = se[1] - se[0];
        ensure!(len.is_nan() || (l - len).abs() < 1e-3, "{patch}: different look length");
        len = l;
        let idx: Vec<usize> = m.iter().map(|&t| look_slot(&mut mid, &mut per_look, &mut groups, t, 0)).collect();
        let rate = read_vec(&p, "doppler_rate_rad_per_km_s")?;
        let (sc, ncc) = (read_vec(&s, "shift_cross_km")?, read_vec(&s, "peak_ncc")?);
        let (ee, nn) = (read_vec(&s, "shift_east_km")?, read_vec(&s, "shift_north_km")?);
        for k in 0..m.len() {
            if ncc[k] >= min_ncc && ee[k].abs() < max_km && nn[k].abs() < max_km && sc[k].is_finite() {
                per_look[idx[k]].push(rate[k] * sc[k] / std::f64::consts::TAU);
            }
        }
    }
    // Carrier from the patch products unless given.
    let first = a[4].split_once('=').map(|x| x.0).unwrap_or(&a[4]);
    let carrier = match carrier_opt {
        Some(c) => c,
        None => read_vec(&hdf5::File::open(first)?, "carrier_hz")?[0],
    };
    let cycles_per_tecu = 2. * 40.3e16 / (LIGHT * 1e3 * carrier);
    let n: Vec<usize> = per_look.iter().map(|v| v.len()).collect();
    println!("patches per look passing the registration cut: {n:?}");
    let source = format!("the added Doppler that cancels the LROC-registered Doppler error (peak NCC at least {min_ncc}, shift within {max_km} km)");
    let (per_look, mid, groups) = sort_looks(per_look, mid, groups);
    fit_core(per_look, &mid, &groups, len, knot_s, lambda, cycles_per_tecu, &a[3], &a[2], &source, true)
}

/// Index of the look with mid-time t (within 1 ms), appending a new look (in group g) if absent.
fn look_slot(mid: &mut Vec<f64>, per_look: &mut Vec<Vec<f64>>, groups: &mut Vec<usize>, t: f64, g: usize) -> usize {
    if let Some(i) = mid.iter().position(|&x| (x - t).abs() < 1e-3) {
        return i;
    }
    mid.push(t);
    per_look.push(Vec::new());
    groups.push(g);
    mid.len() - 1
}

/// Sort looks by mid-time.
fn sort_looks(per_look: Vec<Vec<f64>>, mid: Vec<f64>, groups: Vec<usize>) -> (Vec<Vec<f64>>, Vec<f64>, Vec<usize>) {
    let mut o: Vec<usize> = (0..mid.len()).collect();
    o.sort_by(|&x, &y| mid[x].total_cmp(&mid[y]));
    (o.iter().map(|&i| per_look[i].clone()).collect(), o.iter().map(|&i| mid[i]).collect(), o.iter().map(|&i| groups[i]).collect())
}

fn solve(mut m: Vec<f64>, mut b: Vec<f64>, n: usize) -> Result<Vec<f64>> {
    for i in 0..n {
        let p = (i..n).max_by(|&x, &y| m[x * n + i].abs().total_cmp(&m[y * n + i].abs())).unwrap();
        ensure!(m[p * n + i].abs() > 1e-300, "singular system");
        if p != i {
            for j in 0..n {
                m.swap(i * n + j, p * n + j);
            }
            b.swap(i, p);
        }
        for r in i + 1..n {
            let f = m[r * n + i] / m[i * n + i];
            for j in i..n {
                m[r * n + j] -= f * m[i * n + j];
            }
            b[r] -= f * b[i];
        }
    }
    let mut x = vec![0.; n];
    for i in (0..n).rev() {
        x[i] = (b[i] - (i + 1..n).map(|j| m[i * n + j] * x[j]).sum::<f64>()) / m[i * n + i];
    }
    Ok(x)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("measure") => measure(&a),
        Some("calibrate") => calibrate(&a),
        Some("fit") => fit_drift(&a),
        Some("fit-lroc") => fit_lroc(&a),
        _ => anyhow::bail!("usage: map-drift measure|calibrate|fit|fit-lroc ..."),
    }
}
