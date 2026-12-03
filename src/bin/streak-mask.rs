//! Detect bright opposite-hemisphere streaks in individual looks with an oriented matched filter
//! and leave the affected look-cells out of the look average.
//!
//! streak-mask PATCH_H5 OUT_H5 [--geometry SECTOR_STATES_H5] [--z 4] [--length-km 30] [--grow 2] [--png PREFIX]
//! With --geometry (and LOLA_DEM_DIR), the line detectors follow each look's predicted streak path
//! on the terrain (see Geo below), so streaks that bend at craters are matched and crater walls,
//! which do not follow these paths over the template length, are not. The problematic streaks are
//! longer than 30 km, hence the default template length. Without --geometry, straight detectors
//! within +-20 degrees of each look's dominant orientation are used.
//! PATCH_H5 holds normalized_look_power (looks x n x n). If it also holds leakage_model (a
//! hemi-leak product), the observed looks are taken as the sum of the two.
//!
//! A streak is a look-specific excess: for look k the relative deviation from the other looks,
//! r_k = y_k / mean_{q != k} y_q - 1, removes the terrain (common to all looks). In a
//! second pass (--passes) the reference leaves out the streak cells found in the other looks. Streaks of one look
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
use lunar_sar::{terrain::Terrain, *};
use std::path::Path;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::*;

/// Streak geometry of a patch: for a cell x at the look mid-time, the opposite-hemisphere point p
/// with the same delay and Doppler (on the LOLA surface), and the path x(t) along which p's echo
/// moves as the Doppler-equator plane turns, also on the LOLA surface. That path is the streak; it
/// bends where the terrain at x is sloped.
struct Geo {
    view: View,
    patch: Patch,
    terrain: Option<Terrain>,
}
impl Geo {
    fn open(states: &str, patch: &str) -> Result<Self> {
        let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
        let terrain = match std::env::var_os("LOLA_DEM_DIR") {
            Some(d) => Some(Terrain::open(Path::new(&d))?),
            None => None,
        };
        println!("streak paths traced on {}", terrain.as_ref().map_or("a sphere".to_string(), |t| format!("LOLA, {} pixels per degree", t.pixels_per_degree())));
        Ok(Geo { view: View::open(states)?, patch: Patch::open(patch, epoch)?, terrain })
    }
    /// Fractional grid position of a surface point.
    fn grid(&self, x: V, east: &[f64]) -> (f64, f64) {
        let pa = &self.patch;
        let u = unit(x);
        let th = dot(u, pa.up).clamp(-1., 1.).acos();
        let s = th.sin();
        let k = if s > 1e-12 { R * th / s } else { R };
        let d = east[1] - east[0];
        ((k * dot(u, pa.eb) - east[0]) / d, (k * dot(u, pa.nb) - east[0]) / d)
    }
    /// Unit streak direction (grid units) at every cell for look k.
    fn tangents(&self, k: usize, n: usize, east: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let (t0, t1) = self.patch.times[k];
        let tm = 0.5 * (t0 + t1);
        let (w0, wa, wb) = (self.view.axis(tm), self.view.axis(tm - 5.), self.view.axis(tm + 5.));
        let ter = self.terrain.as_ref();
        let mut tx = vec![0.; n * n];
        let mut ty = vec![0.; n * n];
        let rows = n.div_ceil(threads());
        std::thread::scope(|s| {
            for (c, (cx, cy)) in tx.chunks_mut(rows * n).zip(ty.chunks_mut(rows * n)).enumerate() {
                s.spawn(move || {
                    for q in 0..cx.len() {
                        let cell = c * rows * n + q;
                        let (i, j) = (cell % n, cell / n);
                        let q0 = self.patch.point(i, j).map(|v| R * v);
                        let x = match ter {
                            Some(t) => t.point(q0),
                            None => q0,
                        };
                        let p = mirror_on(x, w0, ter);
                        let (a, b) = (self.grid(mirror_on(p, wa, ter), east), self.grid(mirror_on(p, wb, ter), east));
                        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
                        let l = dx.hypot(dy).max(1e-12);
                        cx[q] = dx / l;
                        cy[q] = dy / l;
                    }
                });
            }
        });
        (tx, ty)
    }
}

/// Follow streaks from the long-filter detections (best > z) along the traced path, allowing
/// +-lateral cells of sideways movement per step to stay on the ridge of the short-window response
/// where the terrain model misplaces the path. Returns the accepted cells.
#[allow(clippy::too_many_arguments)]
fn track(best: &[f64], short: &[f64], tx: &[f64], ty: &[f64], n: usize, z: f64, z_low: f64, gap: usize, lateral: i64) -> Vec<usize> {
    let mut seeds: Vec<usize> = (0..n * n).filter(|&c| best[c] > z).collect();
    seeds.sort_by(|&a, &b| best[b].total_cmp(&best[a]));
    let mut visited = vec![false; n * n];
    let mut out = Vec::new();
    for s0 in seeds {
        if visited[s0] {
            continue;
        }
        visited[s0] = true;
        for sign in [-1., 1.] {
            let (mut x, mut y) = ((s0 % n) as f64, (s0 / n) as f64);
            let (mut px, mut py) = (tx[s0], ty[s0]);
            let mut misses = 0;
            for _ in 0..4 * n {
                let (ax, ay) = (bil(tx, n, x, y), bil(ty, n, x, y));
                if !ax.is_finite() {
                    break;
                }
                let (ax, ay) = if ax * px + ay * py < 0. { (-ax, -ay) } else { (ax, ay) };
                px = ax;
                py = ay;
                let (cx, cy) = (x + sign * ax, y + sign * ay);
                // Best candidate across the path.
                let mut bestc: Option<(f64, f64, f64)> = None;
                for o in -lateral..=lateral {
                    let (qx, qy) = (cx - o as f64 * ay, cy + o as f64 * ax);
                    let (i, j) = (qx.round(), qy.round());
                    if i < 0. || j < 0. || i >= n as f64 || j >= n as f64 {
                        continue;
                    }
                    let v = short[j as usize * n + i as usize];
                    // Prefer staying near the path: small penalty per cell of sideways movement.
                    let score = v - 0.25 * (o as f64).abs();
                    if v.is_finite() && bestc.is_none_or(|b| score > b.0) {
                        bestc = Some((score, qx, qy));
                    }
                }
                let Some((_, qx, qy)) = bestc else { break };
                let c = qy.round() as usize * n + qx.round() as usize;
                if short[c] > z_low {
                    misses = 0;
                    (x, y) = (qx, qy);
                    if !visited[c] {
                        out.push(c);
                    }
                    visited[c] = true;
                } else {
                    misses += 1;
                    if misses > gap {
                        break;
                    }
                    (x, y) = (cx, cy);
                }
            }
        }
    }
    out
}

/// Gaussian smoothing (sigma in cells), separable, ignoring non-finite cells.
fn gauss(img: &[f64], n: usize, sig: f64) -> Vec<f64> {
    let h = (3. * sig).ceil() as i64;
    let w: Vec<f64> = (-h..=h).map(|i| (-0.5 * (i as f64 / sig).powi(2)).exp()).collect();
    let pass = |src: &[f64], horiz: bool| -> Vec<f64> {
        let mut out = vec![f64::NAN; n * n];
        for j in 0..n {
            for i in 0..n {
                let (mut a, mut ws) = (0., 0.);
                for (q, wq) in w.iter().enumerate() {
                    let o = q as i64 - h;
                    let (ii, jj) = if horiz { (i as i64 + o, j as i64) } else { (i as i64, j as i64 + o) };
                    if ii < 0 || jj < 0 || ii >= n as i64 || jj >= n as i64 {
                        continue;
                    }
                    let v = src[jj as usize * n + ii as usize];
                    if v.is_finite() {
                        a += wq * v;
                        ws += wq;
                    }
                }
                if ws > 0. {
                    out[j * n + i] = a / ws;
                }
            }
        }
        out
    };
    pass(&pass(img, true), false)
}

/// (x - median) / robust standard deviation of a matched-filter response (noise scale for the
/// detection threshold only).
fn normalise(resp: &[f64]) -> Vec<f64> {
    let mut v: Vec<f64> = resp.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return resp.to_vec();
    }
    v.sort_by(f64::total_cmp);
    let med = v[v.len() / 2];
    let mut dev: Vec<f64> = v.iter().map(|x| (x - med).abs()).collect();
    dev.sort_by(f64::total_cmp);
    let sig = 1.4826 * dev[dev.len() / 2];
    resp.iter().map(|x| (x - med) / sig).collect()
}

/// Matched filter along the traced streak paths: mean of r along the streamline of the tangent
/// field through each cell (half_len one-cell steps each way, midpoint integration; at least a third
/// of the path inside the patch), then the zero-mean cross profile across the local direction.
fn traced_response(r: &[f64], n: usize, tx: &[f64], ty: &[f64], half_len: usize) -> Vec<f64> {
    let along = traced_along(r, n, tx, ty, half_len);
    let rows = n.div_ceil(threads());
    let mut out = vec![f64::NAN; n * n];
    let along = &along;
    std::thread::scope(|s| {
        for (c, ch) in out.chunks_mut(rows * n).enumerate() {
            s.spawn(move || {
                for (q, v) in ch.iter_mut().enumerate() {
                    let cell = c * rows * n + q;
                    let (i, j) = ((cell % n) as f64, (cell / n) as f64);
                    let (nx, ny) = (-ty[cell], tx[cell]);
                    let mut acc = 0.;
                    let mut good = true;
                    for (o, w) in [(-4., -0.5), (-3., -0.5), (-2., -0.5), (-1., 1.), (0., 1.), (1., 1.), (2., -0.5), (3., -0.5), (4., -0.5)] {
                        let g = bil(along, n, i + o * nx, j + o * ny);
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

/// Mean of r along the streamline of the tangent field through each cell (half_len one-cell steps
/// each way, midpoint integration); NaN where less than a third of the path is inside the patch.
fn traced_along(r: &[f64], n: usize, tx: &[f64], ty: &[f64], half_len: usize) -> Vec<f64> {
    let mut along = vec![f64::NAN; n * n];
    let rows = n.div_ceil(threads());
    std::thread::scope(|s| {
        for (c, ch) in along.chunks_mut(rows * n).enumerate() {
            s.spawn(move || {
                for (q, v) in ch.iter_mut().enumerate() {
                    let cell = c * rows * n + q;
                    let (i0, j0) = ((cell % n) as f64, (cell / n) as f64);
                    let (mut acc, mut cnt) = (r[cell], 1.);
                    for sign in [-1., 1.] {
                        let (mut x, mut y) = (i0, j0);
                        let (mut px, mut py) = (tx[cell], ty[cell]);
                        for _ in 0..half_len {
                            let (ax, ay) = (bil(tx, n, x, y), bil(ty, n, x, y));
                            if !ax.is_finite() {
                                break;
                            }
                            // Keep a consistent sense along the path.
                            let (ax, ay) = if ax * px + ay * py < 0. { (-ax, -ay) } else { (ax, ay) };
                            let (mx, my) = (x + 0.5 * sign * ax, y + 0.5 * sign * ay);
                            let (bx, by) = (bil(tx, n, mx, my), bil(ty, n, mx, my));
                            if !bx.is_finite() {
                                break;
                            }
                            let (bx, by) = if bx * ax + by * ay < 0. { (-bx, -by) } else { (bx, by) };
                            let l = bx.hypot(by).max(1e-12);
                            x += sign * bx / l;
                            y += sign * by / l;
                            px = bx;
                            py = by;
                            let g = bil(r, n, x, y);
                            if !g.is_finite() {
                                break;
                            }
                            acc += g;
                            cnt += 1.;
                        }
                    }
                    if cnt >= (2 * half_len + 1) as f64 / 3. {
                        *v = acc / cnt;
                    }
                }
            });
        }
    });
    along
}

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
    // --bg-fixed: use the model's own scale (e.g. hemi-leak --scale from simulation), no fit.
    let bg_fixed = a.iter().any(|v| v == "--bg-fixed");
    a.retain(|v| v != "--bg-fixed");
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let z: f64 = take("--z").map(|s| s.parse()).transpose()?.unwrap_or(4.);
    let len_km: f64 = take("--length-km").map(|s| s.parse()).transpose()?.unwrap_or(30.);
    let geometry = take("--geometry");
    // Tracking from the long-filter detections (needs --geometry): along the traced path, one cell
    // per step, the best of +-lateral cells across it on the short-window response, accepted above
    // z_low; up to gap steps below it are bridged. --z-low none disables tracking.
    let z_low: f64 = match take("--z-low").as_deref() {
        Some("none") => f64::NAN,
        Some(v) => v.parse()?,
        None => 2.5,
    };
    // Faint background leakage: a hemi-leak product on the same grid; its leakage_model, smoothed
    // with a Gaussian of --smooth-km (so placement errors of a few hundred metres do not matter),
    // is scaled by least squares on the cells not flagged and subtracted from each look.
    let leak_model = take("--leak-model");
    let smooth_km: f64 = take("--smooth-km").map(|s| s.parse()).transpose()?.unwrap_or(1.);
    // Data-driven leakage removal (needs --geometry): each look's positive deviation from the
    // mean of the other (cleaned) looks, averaged along that look's traced streak paths over
    // --clean-km, is taken as its leakage and subtracted (3 iterations); 0 disables.
    let clean_km: f64 = take("--clean-km").map(|s| s.parse()).transpose()?.unwrap_or(10.);
    // Leakage-weighted mean (needs --geometry): each look's relative excess over the weighted mean
    // of the other looks, averaged along that look's traced paths over --clean-km, sets its weight
    // w = 1 / (1 + (excess / (kappa sigma))^2), sigma the noise scale of the along-path average
    // (3 iterations). Looks are down-weighted, never subtracted or dropped.
    let kappa: f64 = take("--kappa").map(|s| s.parse()).transpose()?.unwrap_or(2.);
    let global_leak = take("--global-leak");
    let global_dataset = take("--global-dataset").unwrap_or_else(|| "leakage".into());
    let global_cut: f64 = take("--global-cut-km").map(|s| s.parse()).transpose()?.unwrap_or(100.);
    let passes: usize = take("--passes").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let short_km: f64 = take("--short-km").map(|s| s.parse()).transpose()?.unwrap_or(1.);
    let gap_km: f64 = take("--gap-km").map(|s| s.parse()).transpose()?.unwrap_or(1.);
    let lateral: i64 = take("--lateral").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let grow: usize = take("--grow").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let png = take("--png");
    ensure!(a.len() == 3, "usage: streak-mask PATCH_H5 OUT_H5 [--geometry SECTOR_STATES_H5] [--z 4] [--length-km 30] [--grow 2] [--png PREFIX]");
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
    let short_half = ((0.5 * short_km / d).round() as usize).max(1);
    let gap = ((gap_km / d).round() as usize).max(1);
    let geo = match &geometry {
        Some(g) => Some(Geo::open(g, &a[1])?),
        None => None,
    };
    let ok: Vec<bool> = (0..nn).map(|c| (0..looks).all(|k| y[k * nn + c].is_finite() && y[k * nn + c] > 0.)).collect();
    // Diffuse leakage from the global two-hemisphere inversion (global-invert, area-corrected
    // units): per look, bilinear at each cell, divided by the look's area density 1e6 |q . (u x
    // du/dt)| to patch units, and subtracted. Look-cells within --global-cut-km of the look's
    // Doppler equator (no data in the inversion) get zero weight in the leakage-weighted mean.
    let y0 = y.clone();
    let mut cut = vec![0f64; looks * nn];
    if let Some(path) = &global_leak {
        let g = geo.as_ref().ok_or_else(|| anyhow::anyhow!("--global-leak needs --geometry"))?;
        let gh = hdf5::File::open(path)?;
        let gds = gh.dataset(&global_dataset)?;
        let (gk, gy, gx) = (gds.shape()[0], gds.shape()[1], gds.shape()[2]);
        ensure!(gk == looks, "global leakage has {gk} looks");
        let gl = gds.read_raw::<f32>()?;
        let glr = read_vec(&gh, "lon_range_deg")?;
        let gppd = read_vec(&gh, "pixels_per_degree")?[0];
        let (mut removed, mut total) = (0., 0.);
        for k in 0..looks {
            let (t0, t1) = g.patch.times[k];
            let tm = 0.5 * (t0 + t1);
            let (va, vb, vu) = (g.view.at(tm - 1.), g.view.at(tm + 1.), g.view.at(tm));
            let w = cross(vu, [0, 1, 2].map(|q| (vb[q] - va[q]) / 2.));
            let wn = dot(w, w).sqrt();
            for c in 0..nn {
                let q = g.patch.point(c % n, c / n);
                if R * dot(q, w).abs() / wn < global_cut {
                    cut[k * nn + c] = 1.;
                    continue;
                }
                let (lo, la) = lonlat(q);
                let fx = (lo - glr[0]).rem_euclid(360.) * gppd - 0.5;
                let fy = (90. - la) * gppd - 0.5;
                if fx < 0. || fy < 0. || fx >= (gx - 1) as f64 || fy >= (gy - 1) as f64 {
                    continue;
                }
                let (i, j) = (fx as usize, fy as usize);
                let (tx, ty) = (fx - i as f64, fy - j as f64);
                let at = |ii: usize, jj: usize| -> f64 { let v = gl[k * gx * gy + jj * gx + ii] as f64; if v.is_finite() { v } else { 0. } };
                let l = at(i, j) * (1. - tx) * (1. - ty) + at(i + 1, j) * tx * (1. - ty) + at(i, j + 1) * (1. - tx) * ty + at(i + 1, j + 1) * tx * ty;
                let lp = l / (1e6 * dot(q, w).abs());
                y[k * nn + c] -= lp;
                if ok[c] {
                    removed += lp;
                    total += y0[k * nn + c];
                }
            }
        }
        println!("global diffuse leakage removed: {:.3} of the total look power; {:.1} % of look-cells within {global_cut} km of their Doppler equator", removed / total, 100. * cut.iter().sum::<f64>() / (looks * nn) as f64);
    }
    let mut mask = vec![0u8; looks * nn];
    for pass in 0..passes {
    let prev = mask.clone();
    mask.iter_mut().for_each(|v| *v = 0);
    if passes > 1 {
        println!("pass {}", pass + 1);
    }
    for k in 0..looks {
        let r: Vec<f64> = (0..nn)
            .map(|c| {
                if !ok[c] {
                    return 0.;
                }
                // Reference: mean of the other looks, leaving out their streak cells found in the
                // previous pass (all other looks if none remain).
                let keep: Vec<usize> = (0..looks).filter(|&q| q != k && prev[q * nn + c] == 0).collect();
                let o = if keep.is_empty() {
                    (0..looks).filter(|&q| q != k).map(|q| y[q * nn + c]).sum::<f64>() / (looks - 1) as f64
                } else {
                    keep.iter().map(|&q| y[q * nn + c]).sum::<f64>() / keep.len() as f64
                };
                (y[k * nn + c] / o - 1.).clamp(-1., 10.)
            })
            .collect();
        let mut tracked: Vec<usize> = Vec::new();
        let best = match &geo {
            Some(g) => {
                let (tx, ty) = g.tangents(k, n, &east);
                let best = normalise(&traced_response(&r, n, &tx, &ty, half_len));
                if z_low.is_finite() {
                    let short = normalise(&traced_response(&r, n, &tx, &ty, short_half));
                    tracked = track(&best, &short, &tx, &ty, n, z, z_low, gap, lateral);
                }
                best
            }
            None => {
                // Dominant orientation (structure tensor of r; streaks run across the main gradient).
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
                    let resp = normalise(&response(&r, n, th0 + f64::to_radians(da), half_len));
                    for (b, x) in best.iter_mut().zip(&resp) {
                        if x.is_finite() {
                            *b = b.max(*x);
                        }
                    }
                }
                best
            }
        };
        let mut flagged: Vec<usize> = (0..nn).filter(|&c| ok[c] && best[c] > z).collect();
        let seeds = flagged.len();
        flagged.extend(tracked.iter().copied().filter(|&c| ok[c]));
        for &c in &flagged {
            let (i, j) = (c % n, c / n);
            for jj in j.saturating_sub(grow)..(j + grow + 1).min(n) {
                for ii in i.saturating_sub(grow)..(i + grow + 1).min(n) {
                    mask[k * nn + jj * n + ii] = 1;
                }
            }
        }
        let frac = mask[k * nn..(k + 1) * nn].iter().filter(|v| **v > 0).count() as f64 / nn as f64;
        println!("look {}: {:.2} % of cells flagged ({:.2} % detected by the long filter, {:.2} % by tracking)", k + 1, 100. * frac, 100. * seeds as f64 / nn as f64, 100. * tracked.len() as f64 / nn as f64);
    }
    }
    let keep_of = |c: usize| -> Vec<usize> {
        let keep: Vec<usize> = (0..looks).filter(|&k| mask[k * nn + c] == 0).collect();
        if keep.len() >= 2 { keep } else { (0..looks).collect() }
    };
    // Smoothed background leakage per look, scaled.
    let mut bg = vec![0f64; looks * nn];
    let mut bg_scale = f64::NAN;
    if let Some(path) = &leak_model {
        let lm: Vec<f64> = hdf5::File::open(path)?.dataset("leakage_model")?.read_raw::<f32>()?.iter().map(|v| *v as f64).collect();
        ensure!(lm.len() == looks * nn, "leakage model grid differs from the patch");
        let sig = smooth_km / d;
        for k in 0..looks {
            let sm = gauss(&lm[k * nn..(k + 1) * nn], n, sig);
            bg[k * nn..(k + 1) * nn].copy_from_slice(&sm);
        }
        let (mut sxy, mut sxx) = (0., 0.);
        for c in 0..nn {
            if !ok[c] {
                continue;
            }
            let ks = keep_of(c);
            let m = ks.len() as f64;
            let yb = ks.iter().map(|&k| y[k * nn + c]).sum::<f64>() / m;
            let lb = ks.iter().map(|&k| bg[k * nn + c]).sum::<f64>() / m;
            if !lb.is_finite() {
                continue;
            }
            for &k in &ks {
                let dl = bg[k * nn + c] - lb;
                sxy += (y[k * nn + c] - yb) * dl / (yb * yb);
                sxx += dl * dl / (yb * yb);
            }
        }
        bg_scale = if bg_fixed { 1. } else if sxx > 0. { sxy / sxx } else { 0. };
        for v in bg.iter_mut() {
            *v = if v.is_finite() { *v * bg_scale } else { 0. };
        }
        println!("background leakage scale {bg_scale:.3} (smoothing {smooth_km} km)");
    }
    let mut clean_mean: Option<Vec<f64>> = None;
    let mut weighted_mean: Option<Vec<f64>> = None;
    let mut cleaned: Option<Vec<f64>> = None;
    if let (Some(g), true) = (&geo, clean_km > 0.) {
        let ch = ((0.5 * clean_km / d).round() as usize).max(1);
        let tang: Vec<(Vec<f64>, Vec<f64>)> = (0..looks).map(|k| g.tangents(k, n, &east)).collect();
        let mut yc = y.clone();
        for it in 0..3 {
            let mut next = yc.clone();
            for k in 0..looks {
                let dev: Vec<f64> = (0..nn)
                    .map(|c| {
                        if !ok[c] {
                            return f64::NAN;
                        }
                        let o = (0..looks).filter(|&q| q != k).map(|q| yc[q * nn + c]).sum::<f64>() / (looks - 1) as f64;
                        y[k * nn + c] - o
                    })
                    .collect();
                let lk = traced_along(&dev, n, &tang[k].0, &tang[k].1, ch);
                for c in 0..nn {
                    let l = if lk[c].is_finite() { lk[c].max(0.) } else { 0. };
                    next[k * nn + c] = y[k * nn + c] - l;
                }
            }
            yc = next;
            let frac: f64 = (0..looks * nn).filter(|&q| ok[q % nn]).map(|q| (y[q] - yc[q]) / y[q].max(1e-30)).sum::<f64>() / (looks * ok.iter().filter(|v| **v).count()) as f64;
            println!("cleaning iteration {}: mean removed fraction of look power {:.3}", it + 1, frac);
        }
        // Leakage-weighted mean.
        let mut w: Vec<f64> = cut.iter().map(|c| 1. - c).collect();
        for it in 0..3 {
            let mut next = w.clone();
            for k in 0..looks {
                let rel: Vec<f64> = (0..nn)
                    .map(|c| {
                        if !ok[c] {
                            return f64::NAN;
                        }
                        let (mut a, mut b) = (0., 0.);
                        for q in (0..looks).filter(|&q| q != k) {
                            a += w[q * nn + c] * y[q * nn + c];
                            b += w[q * nn + c];
                        }
                        if b <= 0. { 0. } else { y[k * nn + c] / (a / b) - 1. }
                    })
                    .collect();
                let lk = traced_along(&rel, n, &tang[k].0, &tang[k].1, ch);
                let z = normalise(&lk);
                for c in 0..nn {
                    let e = if z[c].is_finite() { z[c].max(0.) } else { 0. };
                    next[k * nn + c] = (1. - cut[k * nn + c]) / (1. + (e / kappa).powi(2));
                }
            }
            w = next;
            let low = w.iter().enumerate().filter(|(q, v)| ok[q % nn] && **v < 0.5).count() as f64 / (looks * ok.iter().filter(|v| **v).count()) as f64;
            println!("weighting iteration {}: {:.2} % of look-cells below half weight", it + 1, 100. * low);
        }
        weighted_mean = Some((0..nn).map(|c| if ok[c] { let (a, b) = (0..looks).fold((0., 0.), |(a, b), k| (a + w[k * nn + c] * y[k * nn + c], b + w[k * nn + c])); if b > 0. { a / b } else { f64::NAN } } else { f64::NAN }).collect());
        clean_mean = Some((0..nn).map(|c| if ok[c] { (0..looks).map(|k| yc[k * nn + c]).sum::<f64>() / looks as f64 } else { f64::NAN }).collect());
        cleaned = Some(yc);
    }
    let mut used = vec![0u8; nn];
    let mut mean = vec![f64::NAN; nn];
    let mut masked = vec![f64::NAN; nn];
    let mut plain = vec![f64::NAN; nn];
    for c in 0..nn {
        if !ok[c] {
            continue;
        }
        let ks = keep_of(c);
        used[c] = ks.len() as u8;
        masked[c] = ks.iter().map(|&k| y[k * nn + c]).sum::<f64>() / ks.len() as f64;
        mean[c] = ks.iter().map(|&k| y[k * nn + c] - bg[k * nn + c]).sum::<f64>() / ks.len() as f64;
        plain[c] = (0..looks).map(|k| y0[k * nn + c]).sum::<f64>() / looks as f64;
    }
    // Look-to-look spread of log power over the kept looks (5 x 5 cell blocks), before and after
    // the background subtraction.
    let spread = |sub: bool| -> f64 {
        let b = 5;
        let (mut s2, mut cnt) = (0., 0.);
        for jb in 0..n / b {
            for ib in 0..n / b {
                let cs: Vec<usize> = (0..b * b).map(|q| (jb * b + q / b) * n + ib * b + q % b).collect();
                if !cs.iter().all(|&c| ok[c]) {
                    continue;
                }
                // Looks kept in every cell of the block.
                let ks: Vec<usize> = (0..looks).filter(|&k| cs.iter().all(|&c| mask[k * nn + c] == 0)).collect();
                if ks.len() < 2 {
                    continue;
                }
                let v: Vec<f64> = ks.iter().map(|&k| cs.iter().map(|&c| y[k * nn + c] - if sub { bg[k * nn + c] } else { 0. }).sum::<f64>() / (b * b) as f64).collect();
                if v.iter().any(|x| *x <= 0.) {
                    continue;
                }
                let v: Vec<f64> = v.iter().map(|x| 10. * x.log10()).collect();
                let mu = v.iter().sum::<f64>() / v.len() as f64;
                s2 += v.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (v.len() - 1) as f64;
                cnt += 1.;
            }
        }
        (s2 / cnt).sqrt()
    };
    if let Some(yc) = &cleaned {
        let sp = |img: &[f64]| -> f64 {
            let b = 5;
            let (mut s2, mut cnt) = (0., 0.);
            for jb in 0..n / b {
                for ib in 0..n / b {
                    let cs: Vec<usize> = (0..b * b).map(|q| (jb * b + q / b) * n + ib * b + q % b).collect();
                    if !cs.iter().all(|&c| ok[c]) {
                        continue;
                    }
                    let v: Vec<f64> = (0..looks).map(|k| cs.iter().map(|&c| img[k * nn + c]).sum::<f64>() / (b * b) as f64).collect();
                    if v.iter().any(|x| *x <= 0.) {
                        continue;
                    }
                    let v: Vec<f64> = v.iter().map(|x| 10. * x.log10()).collect();
                    let mu = v.iter().sum::<f64>() / looks as f64;
                    s2 += v.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (looks - 1) as f64;
                    cnt += 1.;
                }
            }
            (s2 / cnt).sqrt()
        };
        println!("look-to-look spread of all looks (5 x 5 cells): {:.3} dB plain, {:.3} dB after the along-path cleaning", sp(&y), sp(yc));
    }
    println!("look-to-look spread of kept looks (5 x 5 cells): {:.3} dB{}", spread(false), if leak_model.is_some() { format!(" -> {:.3} dB after the background subtraction", spread(true)) } else { String::new() });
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
    if let (Some(cm), Some(yc)) = (&clean_mean, &cleaned) {
        f.new_dataset::<f32>().shape((1, n, n)).create("cleaned_mean")?.write_raw(&cm.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
        f.new_dataset::<f32>().shape((looks, n, n)).create("cleaned_looks")?.write_raw(&yc.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
        save_vec(&f, "clean_km", &[clean_km])?;
        if let Some(wm) = &weighted_mean {
            f.new_dataset::<f32>().shape((1, n, n)).create("leakage_weighted_mean")?.write_raw(&wm.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
            save_vec(&f, "kappa", &[kappa])?;
        }
    }
    if leak_model.is_some() {
        save_vec(&f, "background_scale_smoothing_km", &[bg_scale, smooth_km])?;
        f.new_dataset::<f32>().shape((looks, n, n)).create("background_leakage")?.write_raw(&bg.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    }
    text(&f, "streak_mask_method", "Per look, relative deviation from the mean of the other looks, filtered with oriented line detectors (+-20 deg of the look's dominant streak orientation; along-line mean, zero-mean 3-cell cross profile); cells above z robust standard deviations, grown by the given number of cells, are left out of the look mean (all looks used where fewer than two remain).")?;
    if let Some(p) = png {
        render(&format!("{p}-before.png"), &plain, &east, None)?;
        render(&format!("{p}-after.png"), &masked, &east, Some(&plain))?;
        if let Some(cm) = &clean_mean {
            render(&format!("{p}-clean.png"), cm, &east, Some(&plain))?;
        }
        if let Some(wm) = &weighted_mean {
            render(&format!("{p}-weighted.png"), wm, &east, None)?;
        }
        if leak_model.is_some() {
            render(&format!("{p}-after-bg.png"), &mean, &east, Some(&plain))?;
            let bgm: Vec<f64> = (0..nn).map(|c| if ok[c] { (0..looks).map(|k| bg[k * nn + c]).sum::<f64>() / looks as f64 + 1e-12 } else { f64::NAN }).collect();
            render(&format!("{p}-bg.png"), &bgm, &east, Some(&plain))?;
        }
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
