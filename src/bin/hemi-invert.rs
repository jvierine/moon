//! Joint least-squares inversion of the opposite-hemisphere leakage in a patch.
//!
//! hemi-invert SECTOR_STATES_H5 PATCH_H5 MIRROR_MAP_H5 OUT_H5 [--bin 2] [--ppd 120] [--samples 600]
//!     [--weight h|h2] [--mu 0.01,0.1,1] [--iters 40] [--holdout 1,2,...|all|none] [--png PREFIX]
//!
//! Model (after Alvsaker 2022, extended with the smearing of the mirror echoes): look k of the
//! patch is y_k(x) = s_P(x) + (A_k s_M)(x) + noise, where s_P is the patch reflectivity (the same
//! in every look), s_M the reflectivity of the mirror region (in leakage units) and A_k the
//! smearing operator of look k: the Hann^p-weighted time average of s_M at the mirror point of x
//! on the terrain as the Doppler-equator plane turns (see hemi-leak). Eliminating s_P with the
//! look mean leaves d_k = y_k - ybar = (A_k - Abar) s_M. s_M lives on a lon/lat grid (--ppd) over
//! the box the mirror points sweep, and is solved by conjugate gradients on
//!   sum_k (A_k - Abar)^T W (A_k - Abar) delta + lambda delta = sum_k (A_k - Abar)^T W (d_k - (A_k - Abar) s0),
//! s_M = s0 + delta, with the prior s0 = a0 M0 (M0 the mirror-region map MIRROR_MAP_H5, a mosaic
//! power_db raster without the area correction, a0 its least-squares leakage scale) and
//! W = 1 / ybar^2 (speckle). lambda = mu times the mean curvature of the data term along s0.
//! The patch is binned --bin x --bin cells first (the leakage is smooth on the 125 m scale).
//!
//! Validation: for each held-out look h, the inversion uses the other looks only, and y_h is
//! predicted as mean_K(y_k - A_k s_M) + A_h s_M. The weighted squared prediction error is
//! compared with no leakage model (s_M = 0) and with the prior alone (s_M = s0).
//! Finally the inversion is run on all looks with the mu of the best held-out error, and OUT_H5
//! receives the corrected looks y_k - A_k s_M (binned grid), the leakage models, s_M, s0 and the
//! validation table. --png writes PREFIX-{before,model,after}.png (look means) and
//! PREFIX-mirror-{prior,solution}.png.
use anyhow::{ensure, Result};
use lunar_sar::{terrain::Terrain, *};
use std::path::Path;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::*;

/// Bilinear sample positions of every (look, cell, time sample) on the mirror grid.
struct Ops {
    cells: usize,
    m: usize,
    idx: Vec<u32>,   // top-left grid index, u32::MAX outside
    frac: Vec<u16>,  // tx | ty << 8, in 1/255
    wts: Vec<f64>,   // per (look, sample)
    gx: usize,
    gsize: usize,
}

fn threads() -> usize {
    std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8)
}

impl Ops {
    /// (A_k s)(c) for every cell.
    fn forward(&self, k: usize, s: &[f64], out: &mut [f64]) {
        let chunk = self.cells.div_ceil(threads());
        std::thread::scope(|sc| {
            for (q, o) in out.chunks_mut(chunk).enumerate() {
                sc.spawn(move || {
                    for (cc, v) in o.iter_mut().enumerate() {
                        let c = q * chunk + cc;
                        let base = (k * self.cells + c) * self.m;
                        let mut acc = 0.;
                        for t in 0..self.m {
                            let i = self.idx[base + t];
                            if i == u32::MAX {
                                continue;
                            }
                            let i = i as usize;
                            let f = self.frac[base + t];
                            let (tx, ty) = ((f & 255) as f64 / 255., (f >> 8) as f64 / 255.);
                            let g = s[i] * (1. - tx) * (1. - ty) + s[i + 1] * tx * (1. - ty) + s[i + self.gx] * (1. - tx) * ty + s[i + self.gx + 1] * tx * ty;
                            acc += self.wts[k * self.m + t] * g;
                        }
                        *v = acc;
                    }
                });
            }
        });
    }
    /// sum over the given looks of A_k^T r_k (r indexed [look][cell]).
    fn adjoint(&self, ks: &[usize], r: &[Vec<f64>]) -> Vec<f64> {
        let nt = threads();
        let chunk = self.cells.div_ceil(nt);
        let parts: Vec<Vec<f64>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..nt)
                .map(|q| {
                    sc.spawn(move || {
                        let mut g = vec![0f64; self.gsize];
                        for (ki, &k) in ks.iter().enumerate() {
                            for c in q * chunk..((q + 1) * chunk).min(self.cells) {
                                let rv = r[ki][c];
                                if rv == 0. {
                                    continue;
                                }
                                let base = (k * self.cells + c) * self.m;
                                for t in 0..self.m {
                                    let i = self.idx[base + t];
                                    if i == u32::MAX {
                                        continue;
                                    }
                                    let i = i as usize;
                                    let f = self.frac[base + t];
                                    let (tx, ty) = ((f & 255) as f64 / 255., (f >> 8) as f64 / 255.);
                                    let w = rv * self.wts[k * self.m + t];
                                    g[i] += w * (1. - tx) * (1. - ty);
                                    g[i + 1] += w * tx * (1. - ty);
                                    g[i + self.gx] += w * (1. - tx) * ty;
                                    g[i + self.gx + 1] += w * tx * ty;
                                }
                            }
                        }
                        g
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut g = vec![0f64; self.gsize];
        for p in parts {
            for (a, b) in g.iter_mut().zip(p) {
                *a += b;
            }
        }
        g
    }
    /// Look models A_k s for the given looks.
    fn models(&self, ks: &[usize], s: &[f64]) -> Vec<Vec<f64>> {
        ks.iter()
            .map(|&k| {
                let mut o = vec![0.; self.cells];
                self.forward(k, s, &mut o);
                o
            })
            .collect()
    }
    /// sum_k (A_k - Abar)^T W (A_k - Abar) s over the looks ks.
    fn normal(&self, ks: &[usize], w: &[f64], s: &[f64]) -> Vec<f64> {
        let mut f = self.models(ks, s);
        demean_weight(&mut f, w);
        self.adjoint(ks, &f)
    }
}

/// r_k <- W (r_k - mean_k r_k).
fn demean_weight(f: &mut [Vec<f64>], w: &[f64]) {
    let nk = f.len() as f64;
    for c in 0..w.len() {
        let mu = f.iter().map(|v| v[c]).sum::<f64>() / nk;
        for v in f.iter_mut() {
            v[c] = w[c] * (v[c] - mu);
        }
    }
}

fn dotv(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Conjugate gradients for (N + lambda I) x = b from x = 0.
fn cg(ops: &Ops, ks: &[usize], w: &[f64], lambda: f64, b: &[f64], iters: usize) -> Vec<f64> {
    let mut x = vec![0.; b.len()];
    let mut r = b.to_vec();
    let mut p = r.clone();
    let mut rr = dotv(&r, &r);
    let r0 = rr;
    for _ in 0..iters {
        let mut ap = ops.normal(ks, w, &p);
        for (a, q) in ap.iter_mut().zip(&p) {
            *a += lambda * q;
        }
        let alpha = rr / dotv(&p, &ap);
        for i in 0..x.len() {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let rn = dotv(&r, &r);
        if rn < 1e-10 * r0 {
            break;
        }
        let beta = rn / rr;
        rr = rn;
        for i in 0..p.len() {
            p[i] = r[i] + beta * p[i];
        }
    }
    eprintln!("    cg residual {:.2e} of initial", (rr / r0).sqrt());
    x
}

struct Fit {
    s: Vec<f64>,
}

/// Prior scale a0 and the joint solution on looks ks.
fn invert(ops: &Ops, y: &[Vec<f64>], ok: &[bool], ks: &[usize], m0: &[f64], mu: f64, iters: usize) -> (f64, Fit, f64) {
    let cells = ops.cells;
    let nk = ks.len() as f64;
    let ybar: Vec<f64> = (0..cells).map(|c| ks.iter().map(|&k| y[k][c]).sum::<f64>() / nk).collect();
    let w: Vec<f64> = (0..cells).map(|c| if ok[c] { 1. / (ybar[c] * ybar[c]) } else { 0. }).collect();
    // Prior scale: weighted least squares of d_k on (A_k - Abar) M0.
    let mut lm = ops.models(ks, m0);
    let raw = lm.clone();
    demean_weight(&mut lm, &w);
    let (mut sxy, mut sxx) = (0., 0.);
    for (ki, &k) in ks.iter().enumerate() {
        for c in 0..cells {
            if w[c] > 0. {
                let mbar = ks.iter().enumerate().map(|(q, _)| raw[q][c]).sum::<f64>() / nk;
                sxy += lm[ki][c] * (y[k][c] - ybar[c]);
                sxx += lm[ki][c] * (raw[ki][c] - mbar);
            }
        }
    }
    let a0 = if sxx > 0. { sxy / sxx } else { 0. };
    let s0: Vec<f64> = m0.iter().map(|v| a0 * v).collect();
    // Right-hand side with the prior removed.
    let mut res = ops.models(ks, &s0);
    {
        let mut d: Vec<Vec<f64>> = ks.iter().map(|&k| (0..cells).map(|c| y[k][c]).collect()).collect();
        for c in 0..cells {
            let mr = res.iter().map(|v| v[c]).sum::<f64>() / nk;
            for (ki, v) in d.iter_mut().enumerate() {
                v[c] = w[c] * ((v[c] - ybar[c]) - (res[ki][c] - mr));
            }
        }
        res = d;
    }
    let b = ops.adjoint(ks, &res);
    // lambda from the curvature of the data term along s0.
    let ns0 = ops.normal(ks, &w, &s0);
    let curv = dotv(&s0, &ns0) / dotv(&s0, &s0).max(1e-300);
    let lambda = mu * curv;
    let delta = cg(ops, ks, &w, lambda, &b, iters);
    let s: Vec<f64> = s0.iter().zip(&delta).map(|(a, b)| a + b).collect();
    (a0, Fit { s }, lambda)
}

/// Weighted squared error of predicting look h from the looks ks with leakage s.
fn predict_err(ops: &Ops, y: &[Vec<f64>], ok: &[bool], ks: &[usize], h: usize, s: &[f64]) -> (f64, f64) {
    let cells = ops.cells;
    let nk = ks.len() as f64;
    let lm = ops.models(ks, s);
    let mut lh = vec![0.; cells];
    ops.forward(h, s, &mut lh);
    let (mut e, mut wsum) = (0., 0.);
    for c in 0..cells {
        if !ok[c] {
            continue;
        }
        let ybar = ks.iter().map(|&k| y[k][c]).sum::<f64>() / nk;
        let sp = ks.iter().enumerate().map(|(ki, &k)| y[k][c] - lm[ki][c]).sum::<f64>() / nk;
        let pred = sp + lh[c];
        let w = 1. / (ybar * ybar);
        e += w * (y[h][c] - pred).powi(2);
        wsum += 1.;
    }
    (e / wsum, wsum)
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let m: usize = take("--samples").map(|s| s.parse()).transpose()?.unwrap_or(600);
    let bin: usize = take("--bin").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let ppd: f64 = take("--ppd").map(|s| s.parse()).transpose()?.unwrap_or(120.);
    let iters: usize = take("--iters").map(|s| s.parse()).transpose()?.unwrap_or(40);
    let weight = take("--weight").unwrap_or_else(|| "h2".into());
    ensure!(["h", "h2"].contains(&weight.as_str()), "--weight h|h2");
    let mus: Vec<f64> = take("--mu").unwrap_or_else(|| "0.01,0.1,1".into()).split(',').map(|s| s.parse()).collect::<Result<_, _>>()?;
    let holdout = take("--holdout").unwrap_or_else(|| "all".into());
    let png = take("--png");
    ensure!(a.len() == 5, "usage: hemi-invert SECTOR_STATES_H5 PATCH_H5 MIRROR_MAP_H5 OUT_H5 [options]");
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    let view = View::open(&a[1])?;
    let mut pa = Patch::open(&a[2], epoch)?;
    let looks = pa.looks;
    // Bin the patch.
    let n = pa.n / bin;
    let mut pb = vec![f64::NAN; looks * n * n];
    for k in 0..looks {
        for j in 0..n {
            for i in 0..n {
                let mut s = 0.;
                for dj in 0..bin {
                    for di in 0..bin {
                        s += pa.p[k * pa.n * pa.n + (j * bin + dj) * pa.n + i * bin + di];
                    }
                }
                pb[k * n * n + j * n + i] = s / (bin * bin) as f64;
            }
        }
    }
    let east: Vec<f64> = (0..n).map(|i| (0..bin).map(|d| pa.east[i * bin + d]).sum::<f64>() / bin as f64).collect();
    pa.p = pb;
    pa.east = east.clone();
    pa.n = n;
    let cells = n * n;
    let y: Vec<Vec<f64>> = (0..looks).map(|k| pa.p[k * cells..(k + 1) * cells].to_vec()).collect();
    let ok: Vec<bool> = (0..cells).map(|c| (0..looks).all(|k| y[k][c].is_finite() && y[k][c] > 0.)).collect();
    println!("patch {} x {} cells of {:.0} m, {} looks, {} usable cells", n, n, 1000. * (east[1] - east[0]), looks, ok.iter().filter(|v| **v).count());

    let terrain = match std::env::var_os("LOLA_DEM_DIR") {
        Some(d) => Some(Terrain::open(Path::new(&d))?),
        None => None,
    };
    println!("terrain: {}", terrain.as_ref().map_or("sphere".to_string(), |t| format!("LOLA, {} pixels per degree", t.pixels_per_degree())));
    let terrain = terrain.as_ref();

    // Mirror grid over the swept box.
    let (mut lo0, mut lo1, mut la0, mut la1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for &(t0, t1) in &pa.times {
        for (t, _) in samples(t0, t1, 24) {
            let w = view.axis(t);
            for j in (0..n).step_by(20) {
                for i in (0..n).step_by(20) {
                    let (lo, la) = lonlat(reflect(pa.point(i, j), w));
                    lo0 = lo0.min(lo);
                    lo1 = lo1.max(lo);
                    la0 = la0.min(la);
                    la1 = la1.max(la);
                }
            }
        }
    }
    let (lo0, la1) = (lo0 - 0.3, la1 + 0.3);
    let (gx, gy) = (((lo1 + 0.3 - lo0) * ppd).ceil() as usize + 1, ((la1 - (la0 - 0.3)) * ppd).ceil() as usize + 1);
    println!("mirror grid {gx} x {gy} at {ppd} per degree, lon {lo0:.2}.., lat ..{la1:.2}");
    let map = Raster::open(&a[3])?;
    let m0: Vec<f64> = (0..gx * gy).map(|q| map.at(lo0 + ((q % gx) as f64 + 0.5) / ppd, la1 - ((q / gx) as f64 + 0.5) / ppd)).collect();

    // Sample positions.
    let mut idx = vec![u32::MAX; looks * cells * m];
    let mut frac = vec![0u16; looks * cells * m];
    let mut wts = vec![0f64; looks * m];
    for (k, &(t0, t1)) in pa.times.iter().enumerate() {
        let ts: Vec<(V, f64)> = samples(t0, t1, m).into_iter().map(|(t, h)| (view.axis(t), h)).collect();
        let hs: f64 = ts.iter().map(|x| x.1).sum();
        for (t, &(_, h)) in ts.iter().enumerate() {
            wts[k * m + t] = if weight == "h" { h } else { h * h } / hs;
        }
        let chunk = cells.div_ceil(threads()) * m;
        let (pa, ts) = (&pa, &ts);
        std::thread::scope(|s| {
            for (q, (ib, fb)) in idx[k * cells * m..(k + 1) * cells * m].chunks_mut(chunk).zip(frac[k * cells * m..(k + 1) * cells * m].chunks_mut(chunk)).enumerate() {
                s.spawn(move || {
                    for (cc, (ic, fc)) in ib.chunks_mut(m).zip(fb.chunks_mut(m)).enumerate() {
                        let c = q * chunk / m + cc;
                        let q0 = pa.point(c % n, c / n);
                        let x = match terrain {
                            Some(t) => t.point(q0.map(|v| R * v)),
                            None => q0.map(|v| R * v),
                        };
                        for (t, &(w, _)) in ts.iter().enumerate() {
                            let (lo, la) = lonlat(mirror_on(x, w, terrain));
                            let fx = (lo - lo0).rem_euclid(360.) * ppd - 0.5;
                            let fy = (la1 - la) * ppd - 0.5;
                            if fx < 0. || fy < 0. || fx >= (gx - 1) as f64 || fy >= (gy - 1) as f64 {
                                continue;
                            }
                            let (i, j) = (fx as usize, fy as usize);
                            ic[t] = (j * gx + i) as u32;
                            let tx = ((fx - i as f64) * 255.).round() as u16;
                            let ty = ((fy - j as f64) * 255.).round() as u16;
                            fc[t] = tx | ty << 8;
                        }
                    }
                });
            }
        });
    }
    let ops = Ops { cells, m, idx, frac, wts, gx, gsize: gx * gy };
    let outside = ops.idx.iter().filter(|v| **v == u32::MAX).count() as f64 / ops.idx.len() as f64;
    println!("sample positions ready ({:.2} % outside the grid)", 100. * outside);

    // Held-out validation.
    let hold: Vec<usize> = match holdout.as_str() {
        "all" => (0..looks).collect(),
        "none" => vec![],
        s => s.split(',').map(|v| v.parse::<usize>().map(|x| x - 1)).collect::<Result<_, _>>()?,
    };
    let zero = vec![0.; gx * gy];
    let mut table = Vec::new(); // (look, mu (-1 none, 0 prior), err)
    let mut score = vec![0.; mus.len()];
    let mut base_sum = 0.;
    for &h in &hold {
        let ks: Vec<usize> = (0..looks).filter(|&k| k != h).collect();
        let (e_none, _) = predict_err(&ops, &y, &ok, &ks, h, &zero);
        base_sum += e_none;
        let mut line = format!("held-out look {}: no model {e_none:.4}", h + 1);
        let mut prior_done = false;
        for (mi, &mu) in mus.iter().enumerate() {
            let (a0, fit, lambda) = invert(&ops, &y, &ok, &ks, &m0, mu, iters);
            if !prior_done {
                let s0: Vec<f64> = m0.iter().map(|v| a0 * v).collect();
                let (e0, _) = predict_err(&ops, &y, &ok, &ks, h, &s0);
                line += &format!(", prior (a0 {a0:.3}) {e0:.4}");
                table.extend([(h as f64 + 1., -1., e_none), (h as f64 + 1., 0., e0)]);
                prior_done = true;
            }
            let (e, _) = predict_err(&ops, &y, &ok, &ks, h, &fit.s);
            line += &format!(", joint mu {mu} (lambda {lambda:.2e}) {e:.4}");
            table.push((h as f64 + 1., mu, e));
            score[mi] += e;
        }
        println!("{line}");
    }
    let best = if hold.is_empty() { 0 } else { (0..mus.len()).min_by(|&i, &j| score[i].total_cmp(&score[j])).unwrap() };
    if !hold.is_empty() {
        println!("mean held-out error: no model {:.4}; joint {}", base_sum / hold.len() as f64, mus.iter().zip(&score).map(|(m, s)| format!("mu {m}: {:.4}", s / hold.len() as f64)).collect::<Vec<_>>().join(", "));
    }
    let mu = mus[best];

    // Final inversion on all looks.
    let all: Vec<usize> = (0..looks).collect();
    let (a0, fit, lambda) = invert(&ops, &y, &ok, &all, &m0, mu, iters);
    let s0: Vec<f64> = m0.iter().map(|v| a0 * v).collect();
    let models = ops.models(&all, &fit.s);
    let neg = fit.s.iter().filter(|v| **v < 0.).count() as f64 / fit.s.len() as f64;
    println!("final: mu {mu}, lambda {lambda:.2e}, prior scale {a0:.3}; {:.1} % of the mirror solution negative", 100. * neg);
    let corr: Vec<Vec<f64>> = (0..looks).map(|k| (0..cells).map(|c| y[k][c] - models[k][c]).collect()).collect();
    let prior_models = ops.models(&all, &s0);
    let corr0: Vec<Vec<f64>> = (0..looks).map(|k| (0..cells).map(|c| y[k][c] - prior_models[k][c]).collect()).collect();
    let spread = |img: &[Vec<f64>]| -> f64 {
        let b = 4;
        let (mut s, mut cnt) = (0., 0.);
        for jb in 0..n / b {
            for ib in 0..n / b {
                let cs: Vec<usize> = (0..b * b).map(|q| (jb * b + q / b) * n + ib * b + q % b).collect();
                if !cs.iter().all(|&c| ok[c]) {
                    continue;
                }
                let v: Vec<f64> = (0..looks).map(|k| cs.iter().map(|&c| img[k][c]).sum::<f64>() / (b * b) as f64).collect();
                if v.iter().any(|x| *x <= 0.) {
                    continue;
                }
                let v: Vec<f64> = v.iter().map(|x| 10. * x.log10()).collect();
                let mu = v.iter().sum::<f64>() / looks as f64;
                s += v.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (looks - 1) as f64;
                cnt += 1.;
            }
        }
        (s / cnt).sqrt()
    };
    let negc = |img: &[Vec<f64>]| (0..cells).filter(|&c| ok[c] && (0..looks).map(|k| img[k][c]).sum::<f64>() <= 0.).count() as f64 / cells as f64;
    println!("look-to-look spread (4 x 4 binned cells): {:.3} dB before, {:.3} dB prior only, {:.3} dB joint; non-positive mean cells: prior {:.2} %, joint {:.2} %",
        spread(&y), spread(&corr0), spread(&corr), 100. * negc(&corr0), 100. * negc(&corr));

    let f = hdf5::File::create(&a[4])?;
    let flat = |v: &[Vec<f64>]| v.iter().flatten().copied().collect::<Vec<f64>>();
    f.new_dataset::<f64>().shape((looks, n, n)).create("normalized_look_power")?.write_raw(&flat(&corr))?;
    f.new_dataset::<f32>().shape((looks, n, n)).create("leakage_model")?.write_raw(&flat(&models).iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    f.new_dataset::<f32>().shape((gy, gx)).create("mirror_solution")?.write_raw(&fit.s.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    f.new_dataset::<f32>().shape((gy, gx)).create("mirror_prior")?.write_raw(&s0.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    save_vec(&f, "east_km", &east)?;
    save_vec(&f, "north_km", &east)?;
    save_vec(&f, "mirror_grid_lon0_lat_top_ppd", &[lo0, la1, ppd])?;
    save_vec(&f, "mu_lambda_prior_scale", &[mu, lambda, a0])?;
    save_vec(&f, "holdout_look_mu_error", &table.iter().flat_map(|(a, b, c)| [*a, *b, *c]).collect::<Vec<_>>())?;
    let h = hdf5::File::open(&a[2])?;
    for name in ["centre_lon_lat_deg", "utc_look_start_end_s"] {
        if let Ok(v) = read_vec(&h, name) {
            save_vec(&f, name, &v)?;
        }
    }
    text(&f, "leakage", "Opposite-hemisphere leakage removed by a joint least-squares inversion: look power = patch reflectivity + smeared mirror-region reflectivity (Hann-weighted average along the mirror-point track on LOLA terrain); mirror reflectivity solved by conjugate gradients with a Tikhonov prior towards the scaled mirror-region map, weights 1/mean^2. holdout_look_mu_error rows: look, mu (-1 no model, 0 prior only), weighted squared prediction error.")?;

    if let Some(prefix) = png {
        let mean = |img: &[Vec<f64>]| -> Vec<f64> { (0..cells).map(|c| if ok[c] { (0..looks).map(|k| img[k][c]).sum::<f64>() / looks as f64 } else { f64::NAN }).collect() };
        let before = mean(&y);
        for (tag, img) in [("before", before.clone()), ("model", mean(&models)), ("after", mean(&corr))] {
            render_xy(&format!("{prefix}-{tag}.png"), &img, &east, &east, "East (km)", "North (km)", Some(&before))?;
        }
        let lons: Vec<f64> = (0..gx).map(|i| lo0 + (i as f64 + 0.5) / ppd).collect();
        let lats: Vec<f64> = (0..gy).map(|j| la1 - (gy - 1 - j) as f64 / ppd - 0.5 / ppd).collect();
        // Flip rows so latitude increases upwards.
        let flip = |v: &[f64]| -> Vec<f64> { (0..gy).flat_map(|j| v[(gy - 1 - j) * gx..(gy - j) * gx].to_vec()).collect() };
        let (sp, ss) = (flip(&s0), flip(&fit.s));
        render_xy(&format!("{prefix}-mirror-prior.png"), &sp, &lons, &lats, "Longitude (deg)", "Latitude (deg)", Some(&sp))?;
        render_xy(&format!("{prefix}-mirror-solution.png"), &ss, &lons, &lats, "Longitude (deg)", "Latitude (deg)", Some(&sp))?;
    }
    Ok(())
}

/// Grayscale dB image (black low, white high); the colour range is taken from `range_of`.
fn render_xy(path: &str, img: &[f64], xs: &[f64], ys: &[f64], xl: &str, yl: &str, range_of: Option<&[f64]>) -> Result<()> {
    use rustplotlib::*;
    let (nx, ny) = (xs.len(), ys.len());
    let to_db = |v: &[f64]| -> Vec<f64> { v.iter().map(|v| if v.is_finite() && *v > 0. { 10. * v.log10() } else { f64::NAN }).collect() };
    let db = to_db(img);
    let mut fin: Vec<f64> = to_db(range_of.unwrap_or(img)).into_iter().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let edges = |a: &[f64]| -> Vec<f64> {
        let d = a[1] - a[0];
        (0..=a.len()).map(|i| a[0] - 0.5 * d + i as f64 * d).collect()
    };
    let (ex, ey) = (edges(xs), edges(ys));
    let aspect = (ey[ny] - ey[0]) / (ex[nx] - ex[0]);
    let w = 94.;
    let h = (w * aspect).clamp(30., 160.);
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = h + 34.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let ax = Axes::new([ex[0], ex[nx]], [ey[0], ey[ny]], xl, yl);
    let mut panel = Panel::new(Rect::new(18., 6., w, h), ax);
    panel.push(Layer::Pcolormesh(Field::new(ex, ey, shown, sc)?));
    fig.panels.push(panel);
    let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(18., h + 18., w, 2.), sc, "Power relative to median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}
