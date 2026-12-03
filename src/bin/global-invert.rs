//! Joint least-squares separation of the two hemispheres over the whole near side (after Alvsaker
//! 2022, with the smearing of the mirror echoes in the forward model).
//!
//! global-invert LOOK_MAPS_H5 SECTOR_STATES_H5 OUT_H5 [--samples 160] [--iters 40] [--mu 1e-3]
//!     [--png PREFIX]
//! Data: per-look coarse maps Y_k (look-maps). Model: Y_k(x) = s(x) + (A_k s)(x), where A_k s(x) is
//! the Hann^2-weighted mean over the look of s at the point with x's delay and Doppler on the other
//! side of the turning Doppler-equator plane (mirror point on the LOLA surface when LOLA_DEM_DIR is
//! set), sum_j h_j^2 s(m_j(x)) / sum_j h_j, with gain 1 as calibrated by imaging a simulated point
//! scatterer and confirmed on a real isolated bright feature. s is solved on the same grid by
//! conjugate gradients on the weighted normal equations, weights 1 / Ybar^2 (speckle), with a small
//! Tikhonov term mu * c * |s - s0|^2 towards s0 = Ybar / 2 (c the mean data curvature).
//! OUT_H5: reflectivity (ny x nx), leakage (looks x ny x nx, A_k s), mean_look_power, and the
//! relative residual rms per look for s = Ybar without leakage and for the solution.
use anyhow::{ensure, Result};
use lunar_sar::{terrain::Terrain, *};
use std::path::Path;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::*;

fn threads() -> usize {
    std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8)
}

struct Op {
    cells: usize,
    gx: usize,
    m: usize,
    data: Vec<usize>,      // grid index of each data cell
    idx: Vec<u32>,         // [look][data cell][sample] grid index of the bilinear corner, MAX outside
    frac: Vec<u16>,
    wts: Vec<f64>,         // [look][sample]
    ok: Vec<bool>,         // [look][data cell] finite datum
    nearest: bool,         // HEALPix: idx is the pixel itself (no bilinear corners)
}

impl Op {
    fn nd(&self) -> usize {
        self.data.len()
    }
    /// (A_k s) at every data cell.
    fn leak(&self, k: usize, s: &[f64]) -> Vec<f64> {
        let nd = self.nd();
        let mut out = vec![0.; nd];
        let chunk = nd.div_ceil(threads());
        std::thread::scope(|sc| {
            for (q, o) in out.chunks_mut(chunk).enumerate() {
                sc.spawn(move || {
                    for (cc, v) in o.iter_mut().enumerate() {
                        let c = q * chunk + cc;
                        let base = (k * nd + c) * self.m;
                        let mut acc = 0.;
                        for t in 0..self.m {
                            let i = self.idx[base + t];
                            if i == u32::MAX {
                                continue;
                            }
                            let i = i as usize;
                            if self.nearest {
                                acc += self.wts[k * self.m + t] * s[i];
                                continue;
                            }
                            let f = self.frac[base + t];
                            let (tx, ty) = ((f & 255) as f64 / 255., (f >> 8) as f64 / 255.);
                            acc += self.wts[k * self.m + t] * (s[i] * (1. - tx) * (1. - ty) + s[i + 1] * tx * (1. - ty) + s[i + self.gx] * (1. - tx) * ty + s[i + self.gx + 1] * tx * ty);
                        }
                        *v = acc;
                    }
                });
            }
        });
        out
    }
    /// A_k^T r for residuals r at the data cells, summed over looks (grid vector).
    fn leak_t(&self, r: &[Vec<f64>]) -> Vec<f64> {
        let nd = self.nd();
        let nt = threads();
        let chunk = nd.div_ceil(nt);
        let parts: Vec<Vec<f64>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..nt)
                .map(|q| {
                    sc.spawn(move || {
                        let mut g = vec![0f64; self.cells];
                        for (k, rk) in r.iter().enumerate() {
                            for c in q * chunk..((q + 1) * chunk).min(nd) {
                                let rv = rk[c];
                                if rv == 0. {
                                    continue;
                                }
                                let base = (k * nd + c) * self.m;
                                for t in 0..self.m {
                                    let i = self.idx[base + t];
                                    if i == u32::MAX {
                                        continue;
                                    }
                                    let i = i as usize;
                                    let w = rv * self.wts[k * self.m + t];
                                    if self.nearest {
                                        g[i] += w;
                                        continue;
                                    }
                                    let f = self.frac[base + t];
                                    let (tx, ty) = ((f & 255) as f64 / 255., (f >> 8) as f64 / 255.);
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
        let mut g = vec![0f64; self.cells];
        for p in parts {
            for (a, b) in g.iter_mut().zip(p) {
                *a += b;
            }
        }
        g
    }
    /// F_k s = s + A_k s at the data cells.
    fn forward(&self, k: usize, s: &[f64]) -> Vec<f64> {
        let mut l = self.leak(k, s);
        for (c, v) in l.iter_mut().enumerate() {
            *v += s[self.data[c]];
        }
        l
    }
    /// sum_k F_k^T r_k.
    fn adjoint(&self, r: &[Vec<f64>]) -> Vec<f64> {
        let mut g = self.leak_t(r);
        for rk in r {
            for (c, v) in rk.iter().enumerate() {
                g[self.data[c]] += v;
            }
        }
        g
    }
    /// sum_k F_k^T W F_k s (W per data cell and look, zero where no datum).
    fn normal(&self, w: &[Vec<f64>], s: &[f64]) -> Vec<f64> {
        let r: Vec<Vec<f64>> = (0..w.len()).map(|k| self.forward(k, s).iter().zip(&w[k]).map(|(a, b)| a * b).collect()).collect();
        self.adjoint(&r)
    }
}

fn dotv(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let m: usize = take("--samples").map(|s| s.parse()).transpose()?.unwrap_or(160);
    let iters: usize = take("--iters").map(|s| s.parse()).transpose()?.unwrap_or(40);
    let mu: f64 = take("--mu").map(|s| s.parse()).transpose()?.unwrap_or(1e-3);
    let png = take("--png");
    let clip: f64 = take("--clip").map(|s| s.parse()).transpose()?.unwrap_or(2.);
    // --synthetic NOISE: replace the data by F_k s_true times (1 + NOISE g), s_true = 0.6 x the look
    // mean, g Gaussian, to validate the inversion; reports the reflectivity error.
    let synthetic: Option<f64> = take("--synthetic").map(|s| s.parse()).transpose()?;
    ensure!(a.len() == 4, "usage: global-invert LOOK_MAPS_H5 SECTOR_STATES_H5 OUT_H5 [options]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("look_power")?;
    let (looks, gy, gx) = (ds.shape()[0], ds.shape()[1], ds.shape()[2]);
    let y: Vec<f32> = ds.read_raw::<f32>()?;
    let lr = read_vec(&h, "lon_range_deg")?;
    let ppd = read_vec(&h, "pixels_per_degree")?[0];
    // Equal-area HEALPix RING pixels when the maps carry healpix_nside.
    let nside: Option<u64> = read_vec(&h, "healpix_nside").ok().map(|v| v[0] as u64);
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    let times: Vec<(f64, f64)> = read_vec(&h, "utc_look_start_end_s")?.chunks_exact(2).map(|w| (w[0] - epoch, w[1] - epoch)).collect();
    ensure!(times.len() == looks, "look times");
    let view = View::open(&a[2])?;
    let terrain = match std::env::var_os("LOLA_DEM_DIR") {
        Some(d) => Some(Terrain::open(Path::new(&d))?),
        None => None,
    };
    println!("terrain: {}", terrain.as_ref().map_or("sphere".to_string(), |t| format!("LOLA, {} pixels per degree", t.pixels_per_degree())));
    let terrain = terrain.as_ref();
    let cells = gx * gy;
    // Data cells: finite in at least two looks.
    let data: Vec<usize> = (0..cells).filter(|&g| (0..looks).filter(|&k| y[k * cells + g].is_finite() && y[k * cells + g] > 0.).count() >= 2).collect();
    let nd = data.len();
    println!("grid {gx} x {gy} at {ppd} per degree; {nd} cells with data; {looks} looks; {m} track samples per look");
    let ok: Vec<bool> = (0..looks).flat_map(|k| data.iter().map(move |&g| (k, g))).map(|(k, g)| y[k * cells + g].is_finite() && y[k * cells + g] > 0.).collect();
    // Track sample positions.
    let mut idx = vec![u32::MAX; looks * nd * m];
    let mut frac = vec![0u16; looks * nd * m];
    let mut wts = vec![0f64; looks * m];
    for (k, &(t0, t1)) in times.iter().enumerate() {
        let ts: Vec<(V, f64)> = samples(t0, t1, m).into_iter().map(|(t, hh)| (view.axis(t), hh)).collect();
        let hs: f64 = ts.iter().map(|x| x.1).sum();
        for (t, &(_, hh)) in ts.iter().enumerate() {
            wts[k * m + t] = hh * hh / hs;
        }
        let chunk = nd.div_ceil(threads()) * m;
        let (ts, data, lr) = (&ts, &data, &lr);
        std::thread::scope(|s| {
            for (q, (ib, fb)) in idx[k * nd * m..(k + 1) * nd * m].chunks_mut(chunk).zip(frac[k * nd * m..(k + 1) * nd * m].chunks_mut(chunk)).enumerate() {
                s.spawn(move || {
                    for (cc, (ic, fc)) in ib.chunks_mut(m).zip(fb.chunks_mut(m)).enumerate() {
                        let g = data[q * chunk / m + cc];
                        let u = match nside {
                            Some(ns) => lunar_sar::healpix::pix2vec(ns, g as u64),
                            None => {
                                let (lon, lat) = ((lr[0] + ((g % gx) as f64 + 0.5) / ppd).to_radians(), (90. - ((g / gx) as f64 + 0.5) / ppd).to_radians());
                                [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
                            }
                        };
                        let x = match terrain {
                            Some(t) => t.point(u.map(|v| R * v)),
                            None => u.map(|v| R * v),
                        };
                        for (t, &(w, _)) in ts.iter().enumerate() {
                            let mp = mirror_on(x, w, terrain);
                            if let Some(ns) = nside {
                                ic[t] = lunar_sar::healpix::vec2pix(ns, mp) as u32;
                                continue;
                            }
                            let (lo, la) = lonlat(mp);
                            let fx = (lo - lr[0]).rem_euclid(360.) * ppd - 0.5;
                            let fy = (90. - la) * ppd - 0.5;
                            if fx < 0. || fy < 0. || fx >= (gx - 1) as f64 || fy >= (gy - 1) as f64 {
                                continue;
                            }
                            let (i, j) = (fx as usize, fy as usize);
                            ic[t] = (j * gx + i) as u32;
                            fc[t] = ((fx - i as f64) * 255.).round() as u16 | (((fy - j as f64) * 255.).round() as u16) << 8;
                        }
                    }
                });
            }
        });
        println!("look {}: track positions done", k + 1);
    }
    let op = Op { cells, gx, m, data: data.clone(), idx, frac, wts, ok, nearest: nside.is_some() };
    // Data, weights and the starting point.
    // Data at the data cells (0 where a look has none; those carry zero weight).
    let mut yd: Vec<Vec<f64>> = (0..looks).map(|k| data.iter().enumerate().map(|(c, &g)| if op.ok[k * nd + c] { y[k * cells + g] as f64 } else { 0. }).collect()).collect();
    let mut s_true: Option<Vec<f64>> = None;
    if let Some(noise) = synthetic {
        let mut st = vec![0f64; cells];
        for (c, &g) in data.iter().enumerate() {
            let v: Vec<f64> = (0..looks).filter(|&k| op.ok[k * nd + c]).map(|k| yd[k][c]).collect();
            st[g] = 0.6 * v.iter().sum::<f64>() / v.len() as f64;
        }
        let mut seed: u64 = 12345;
        let mut gauss = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            let (a, b) = (u(), u());
            (-2. * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
        };
        for k in 0..looks {
            let f = op.forward(k, &st);
            for c in 0..nd {
                yd[k][c] = f[c] * (1. + noise * gauss());
            }
        }
        println!("synthetic data: s_true = 0.6 x look mean, relative noise {noise}");
        s_true = Some(st);
    }
    let ybar: Vec<f64> = (0..nd)
        .map(|c| {
            let v: Vec<f64> = (0..looks).filter(|&k| op.ok[k * nd + c]).map(|k| yd[k][c]).collect();
            v.iter().sum::<f64>() / v.len() as f64
        })
        .collect();
    let w: Vec<Vec<f64>> = (0..looks).map(|k| (0..nd).map(|c| if op.ok[k * nd + c] { 1. / (ybar[c] * ybar[c]) } else { 0. }).collect()).collect();
    let mut s0 = vec![0f64; cells];
    for (c, &g) in data.iter().enumerate() {
        s0[g] = 0.5 * ybar[c];
    }
    // Residual diagnostics.
    let rel_rms = |s: &[f64], with_leak: bool| -> Vec<f64> {
        (0..looks)
            .map(|k| {
                let f = if with_leak { op.forward(k, s) } else { data.iter().map(|&g| s[g]).collect() };
                let (mut e, mut n) = (0., 0.);
                for c in 0..nd {
                    if op.ok[k * nd + c] {
                        e += ((yd[k][c] - f[c]) / ybar[c]).powi(2);
                        n += 1.;
                    }
                }
                (e / n).sqrt()
            })
            .collect()
    };
    let mut plain = vec![0f64; cells];
    for (c, &g) in data.iter().enumerate() {
        plain[g] = ybar[c];
    }
    let r_plain = rel_rms(&plain, false);
    println!("relative residual rms per look, no leakage model (s = look mean): {}", r_plain.iter().map(|v| format!("{v:.3}")).collect::<Vec<_>>().join(" "));
    // Right-hand side for delta = s - s0.
    let res0: Vec<Vec<f64>> = (0..looks).map(|k| op.forward(k, &s0).iter().enumerate().map(|(c, f)| w[k][c] * (yd[k][c] - f)).collect()).collect();
    let b = op.adjoint(&res0);
    let ns0 = op.normal(&w, &s0);
    let curv = dotv(&s0, &ns0) / dotv(&s0, &s0);
    let lambda = mu * curv;
    let mask: Vec<f64> = {
        let mut v = vec![0f64; cells];
        for &g in &data {
            v[g] = 1.;
        }
        v
    };
    // CG on (N + lambda I) delta = b, restricted to data cells.
    let mut x = vec![0f64; cells];
    let mut r: Vec<f64> = b.iter().zip(&mask).map(|(a, m)| a * m).collect();
    let mut p = r.clone();
    let mut rr = dotv(&r, &r);
    let r0 = rr;
    for it in 0..iters {
        let mut ap = op.normal(&w, &p);
        for i in 0..cells {
            ap[i] = (ap[i] + lambda * p[i]) * mask[i];
        }
        let alpha = rr / dotv(&p, &ap);
        for i in 0..cells {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let rn = dotv(&r, &r);
        if it % 10 == 9 {
            println!("cg iteration {}: residual {:.3e} of initial", it + 1, (rn / r0).sqrt());
        }
        if rn < 1e-12 * r0 {
            break;
        }
        let beta = rn / rr;
        rr = rn;
        for i in 0..cells {
            p[i] = r[i] + beta * p[i];
        }
    }
    let s: Vec<f64> = (0..cells).map(|i| s0[i] + x[i]).collect();
    let r_sol = rel_rms(&s, true);
    println!("relative residual rms per look, joint model: {}", r_sol.iter().map(|v| format!("{v:.3}")).collect::<Vec<_>>().join(" "));
    let neg = data.iter().filter(|&&g| s[g] < 0.).count() as f64 / nd as f64;
    if let Some(st) = &s_true {
        let e: f64 = data.iter().map(|&g| ((s[g] - st[g]) / st[g]).powi(2)).sum::<f64>() / nd as f64;
        let e0: f64 = data.iter().map(|&g| ((plain[g] - st[g]) / st[g]).powi(2)).sum::<f64>() / nd as f64;
        println!("synthetic: relative reflectivity error rms {:.3} (look mean without leakage model: {:.3})", e.sqrt(), e0.sqrt());
    }
    let mask_d: Vec<f64> = {
        let mut v = vec![0f64; cells];
        for &g in &data {
            v[g] = 1.;
        }
        v
    };
    let leaks: Vec<Vec<f64>> = (0..looks).map(|k| op.leak(k, &s)).collect();
    // Diffuse part: the reflectivity clipped at --clip times its local 9 x 9 mean, so compact
    // bright features (whose leakage is a sharp streak, too narrow for this grid) are left out.
    let s_diffuse: Vec<f64> = if nside.is_some() {
        s.iter().map(|v| v.max(0.)).collect()
    } else {
        let h = 4i64;
        let mut out = vec![0f64; cells];
        for &g in &data {
            let (i, j) = ((g % gx) as i64, (g / gx) as i64);
            let (mut a, mut b) = (0f64, 0f64);
            for dj in -h..=h {
                for di in -h..=h {
                    let (ii, jj) = (i + di, j + dj);
                    if ii < 0 || jj < 0 || ii >= gx as i64 || jj >= gy as i64 {
                        continue;
                    }
                    let q = jj as usize * gx + ii as usize;
                    if mask_d[q] > 0. {
                        a += s[q].max(0.);
                        b += 1.;
                    }
                }
            }
            out[g] = s[g].max(0.).min(clip * a / b.max(1.));
        }
        out
    };
    let leaks_d: Vec<Vec<f64>> = (0..looks).map(|k| op.leak(k, &s_diffuse)).collect();
    let fd: f64 = (0..nd).map(|c| (0..looks).map(|k| leaks_d[k][c]).sum::<f64>() / looks as f64 / ybar[c]).sum::<f64>() / nd as f64;
    println!("diffuse leakage (reflectivity clipped at {clip} x its 9 x 9 mean): mean fraction {fd:.3} of the look power");
    let frac_leak: f64 = (0..nd).map(|c| (0..looks).map(|k| leaks[k][c]).sum::<f64>() / looks as f64 / ybar[c]).sum::<f64>() / nd as f64;
    println!("mean leakage fraction of the look power {:.3}; {:.2} % of cells with negative reflectivity", frac_leak, 100. * neg);
    let f = hdf5::File::create(&a[3])?;
    f.new_dataset::<f32>().shape((gy, gx)).create("reflectivity")?.write_raw(&s.iter().zip(&mask).map(|(v, m)| if *m > 0. { *v as f32 } else { f32::NAN }).collect::<Vec<_>>())?;
    f.new_dataset::<f32>().shape((gy, gx)).create("mean_look_power")?.write_raw(&plain.iter().zip(&mask).map(|(v, m)| if *m > 0. { *v as f32 } else { f32::NAN }).collect::<Vec<_>>())?;
    let mut lg = vec![f32::NAN; looks * cells];
    for k in 0..looks {
        for (c, &g) in data.iter().enumerate() {
            lg[k * cells + g] = leaks[k][c] as f32;
        }
    }
    f.new_dataset::<f32>().shape((looks, gy, gx)).create("leakage")?.write_raw(&lg)?;
    let mut ld = vec![f32::NAN; looks * cells];
    for k in 0..looks {
        for (c, &g) in data.iter().enumerate() {
            ld[k * cells + g] = leaks_d[k][c] as f32;
        }
    }
    f.new_dataset::<f32>().shape((looks, gy, gx)).create("leakage_diffuse")?.write_raw(&ld)?;
    save_vec(&f, "lon_range_deg", &lr)?;
    if let Some(ns) = nside {
        save_vec(&f, "healpix_nside", &[ns as f64])?;
        text(&f, "grid", "HEALPix RING scheme (Gorski et al. 2005), Moon-fixed; maps are 1 x npix")?;
    }
    save_vec(&f, "lat_range_deg", &[-90., 90.])?;
    save_vec(&f, "pixels_per_degree", &[ppd])?;
    save_vec(&f, "relative_residual_rms_plain", &r_plain)?;
    save_vec(&f, "relative_residual_rms_joint", &r_sol)?;
    save_vec(&f, "mu_lambda_samples", &[mu, lambda, m as f64])?;
    text(&f, "model", "Y_k = s + A_k s; A_k s(x) = sum_j h_j^2 s(m_j(x)) / sum_j h_j over the look's Hann window, m_j(x) the point with x's delay and Doppler across the Doppler-equator plane at t_j (on LOLA); gain 1 from a simulated point scatterer; weights 1/Ybar^2; Tikhonov towards Ybar/2.")?;
    if let (Some(pre), None) = (png, nside) {
        let lons: Vec<f64> = (0..gx).map(|i| lr[0] + (i as f64 + 0.5) / ppd).collect();
        let lats: Vec<f64> = (0..gy).map(|j| -90. + (j as f64 + 0.5) / ppd).collect();
        let flip = |v: &[f64]| -> Vec<f64> { (0..gy).flat_map(|j| v[(gy - 1 - j) * gx..(gy - j) * gx].iter().zip(&mask[(gy - 1 - j) * gx..(gy - j) * gx]).map(|(a, m)| if *m > 0. { *a } else { f64::NAN }).collect::<Vec<_>>()).collect() };
        let (pf, sf) = (flip(&plain), flip(&s));
        let mean_leak: Vec<f64> = {
            let mut v = vec![0f64; cells];
            for (c, &g) in data.iter().enumerate() {
                v[g] = (0..looks).map(|k| leaks[k][c]).sum::<f64>() / looks as f64;
            }
            flip(&v)
        };
        render(&format!("{pre}-before.png"), &pf, &lons, &lats, &pf)?;
        render(&format!("{pre}-reflectivity.png"), &sf, &lons, &lats, &pf)?;
        render(&format!("{pre}-leakage.png"), &mean_leak, &lons, &lats, &pf)?;
    }
    Ok(())
}

/// Grayscale dB map (black low, white high), range from `range_of`.
fn render(path: &str, img: &[f64], xs: &[f64], ys: &[f64], range_of: &[f64]) -> Result<()> {
    use rustplotlib::*;
    let (nx, ny) = (xs.len(), ys.len());
    let to_db = |v: &[f64]| -> Vec<f64> { v.iter().map(|v| if v.is_finite() && *v > 0. { 10. * v.log10() } else { f64::NAN }).collect() };
    let db = to_db(img);
    let mut fin: Vec<f64> = to_db(range_of).into_iter().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let edges = |a: &[f64]| -> Vec<f64> {
        let d = a[1] - a[0];
        (0..=a.len()).map(|i| a[0] - 0.5 * d + i as f64 * d).collect()
    };
    let (ex, ey) = (edges(xs), edges(ys));
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 9. });
    fig.width_mm = 170.;
    fig.height_mm = 175.;
    fig.raster_dpi = 200.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let ax = Axes::new([ex[0], ex[nx]], [ey[0], ey[ny]], "Longitude (deg)", "Latitude (deg)");
    let mut panel = Panel::new(Rect::new(16., 6., 148., 133.), ax);
    panel.push(Layer::Pcolormesh(Field::new(ex, ey, shown, sc)?));
    fig.panels.push(panel);
    let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(16., 158., 148., 2.), sc, "Power relative to the median of the look mean (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}
