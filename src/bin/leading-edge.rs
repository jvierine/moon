//! Leading-edge delay of the whole-Moon echo against ephemeris and LOLA topography.
//!
//! leading-edge ROOT OUT_H5 [--law LAW_H5] [--bin-seconds B] [--fit-us LO HI] [--shards N]
//!
//! Every pulse's deconvolved power is accumulated on a fine grid (1/8 sample) of delay relative
//! to the predicted sphere sub-radar delay tau_ref(t) = tau_centre(t) - 2R/c, evaluated at the
//! header time with no time-tag offset or delay bias, in bins of B seconds (default 60).
//! For each bin a model profile is built from LOLA LDEM_64 facets within 150 km of the sub-radar
//! point: exact two-way range difference to the radar, the measured angular scattering law at
//! the local incidence, facet area, convolved with the power point response of the 4 MHz
//! inverse filter (flat band, outer 10 % half-band cosine taper). The measured profile is fitted
//! as A * model(tau - s) + B over --fit-us (default -6 to 20 us), giving the delay error s(t).
//! A time-tag error dt (true geometry at header time + dt) gives s = c + tdot(t) dt, an
//! ionospheric slant TEC adds +13.9 ns per TECU (two-way group delay at 440 MHz).
//! Writes per-bin UTC, s, A, B, tdot, fc*tddot, and the measured and model profiles.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    spice::{add, mul, norm, sub, V},
    terrain::Terrain,
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
#[path = "patch_support/scatter.rs"]
#[allow(dead_code)]
mod scatter;
use frame::Frame;

const R: f64 = 1737.4;
const FC: f64 = 440e6;
const FS: f64 = 4e6;
const IPP: f64 = 0.062;
const SPAN_S: f64 = 14400.;
const SUB: usize = 8; // fine bins per sample
const PRE_US: f64 = 20.;
const POST_US: f64 = 60.;

fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: V) -> V {
    mul(a, 1. / norm(a))
}

struct Cheb(Vec<Vec<f64>>);
impl Cheb {
    fn at(&self, t: f64) -> f64 {
        let b = ((t / 600.) as usize).min(self.0.len() - 1);
        eval(&self.0[b], ((t - 600. * b as f64 - 300.) / 300.).clamp(-1., 1.))
    }
}

/// Power point response of the inverse filter on the fine grid, offsets -half..=half.
fn response(half: usize) -> Vec<f64> {
    let n = 4000;
    let band = 0.5 * FS;
    let w: Vec<(f64, f64)> = (0..n)
        .map(|i| {
            let f = -band + (i as f64 + 0.5) * 2. * band / n as f64;
            let edge = 0.9 * band;
            let a = if f.abs() <= edge { 1. } else { 0.5 + 0.5 * (std::f64::consts::PI * (f.abs() - edge) / (band - edge)).cos() };
            (f, a)
        })
        .collect();
    (0..=2 * half)
        .map(|k| {
            let tau = (k as f64 - half as f64) / (FS * SUB as f64);
            let (mut re, mut im) = (0., 0.);
            for &(f, a) in &w {
                re += a * (std::f64::consts::TAU * f * tau).cos();
                im += a * (std::f64::consts::TAU * f * tau).sin();
            }
            re * re + im * im
        })
        .collect()
}

fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let rank0 = world.rank() == 0;
    let args: Vec<String> = std::env::args().collect();
    ensure!(args.len() >= 3, "usage: leading-edge ROOT OUT_H5 [--law LAW_H5] [--bin-seconds B] [--fit-us LO HI] [--shards N]");
    let root = Path::new(&args[1]);
    let (mut law_path, mut bin_s, mut fit_us, mut nshards) = (root.join("scattering-law.h5"), 60., (-6., 20.), 128usize);
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--law" => law_path = args[i + 1].clone().into(),
            "--bin-seconds" => bin_s = args[i + 1].parse()?,
            "--fit-us" => {
                fit_us = (args[i + 1].parse()?, args[i + 2].parse()?);
                i += 1;
            }
            "--shards" => nshards = args[i + 1].parse()?,
            o => anyhow::bail!("unknown option {o}"),
        }
        i += 2;
    }
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6;
    let raw = read_vec(&hdf5::File::open(root.join("sector-states.h5"))?, "frames")?;
    ensure!(raw.len() == 24 * 13 * 36);
    let blocks: Vec<Vec<Frame>> = raw.chunks_exact(13 * 36).map(|b| b.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect()).collect();
    let centre = Cheb(blocks.iter().map(|fr| fit(&fr.iter().map(|f| f.delay([0.; 3])).collect::<Vec<_>>())).collect());
    let view: Vec<Cheb> = (0..3).map(|k| Cheb(blocks.iter().map(|fr| fit(&fr.iter().map(|f| f.view()[k]).collect::<Vec<_>>())).collect())).collect();
    let tref = |t: f64| centre.at(t) - 2. * R / LIGHT;

    // Accumulate measured power relative to tau_ref.
    let nbins = (SPAN_S / bin_s).ceil() as usize;
    let (pre, post) = ((PRE_US * 1e-6 * FS) as i64, (POST_US * 1e-6 * FS) as i64);
    let nfine = ((pre + post) as usize) * SUB + 1;
    let mut acc = vec![0f64; nbins * nfine];
    let mut wsum = vec![0f64; nbins * nfine];
    let mut count = vec![0f64; nbins];
    for shard in (world.rank() as usize..nshards).step_by(world.size() as usize) {
        let h = hdf5::File::open(root.join(format!("experiment-1652-2100/echoes/rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - FS).abs() < 1.);
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1] as i64;
        let (utc, gate) = (read_vec(&h, "utc_s")?, read_vec(&h, "gate_start_s")?);
        for (row, (&u, &g)) in utc.iter().zip(&gate).enumerate() {
            let t = u - epoch;
            if !(0. ..SPAN_S).contains(&t) {
                continue;
            }
            let n = (tref(t).rem_euclid(IPP) - g) * FS;
            let a = n.floor() as i64 - pre;
            let b = n.ceil() as i64 + post + 1;
            if a < 0 || b > ns {
                continue;
            }
            let v: Vec<f32> = ds.read_slice::<f32, _, ndarray::Ix2>((row, a as usize..b as usize, ..))?.into_iter().collect();
            let bin = ((t / bin_s) as usize).min(nbins - 1);
            for (k, z) in v.chunks_exact(2).enumerate() {
                let p = (z[0] as f64).powi(2) + (z[1] as f64).powi(2);
                let x = ((a + k as i64) as f64 - n + pre as f64) * SUB as f64;
                let j = x.floor();
                let f = x - j;
                for (jj, w) in [(j as i64, 1. - f), (j as i64 + 1, f)] {
                    if (0..nfine as i64).contains(&jj) {
                        acc[bin * nfine + jj as usize] += w * p;
                        wsum[bin * nfine + jj as usize] += w;
                    }
                }
            }
            count[bin] += 1.;
        }
    }
    let root_proc = world.process_at_rank(0);
    let mut tot = vec![0f64; acc.len()];
    let mut totw = vec![0f64; acc.len()];
    let mut totc = vec![0f64; nbins];
    if rank0 {
        root_proc.reduce_into_root(&acc[..], &mut tot[..], SystemOperation::sum());
        root_proc.reduce_into_root(&wsum[..], &mut totw[..], SystemOperation::sum());
        root_proc.reduce_into_root(&count[..], &mut totc[..], SystemOperation::sum());
    } else {
        root_proc.reduce_into(&acc[..], SystemOperation::sum());
        root_proc.reduce_into(&wsum[..], SystemOperation::sum());
        root_proc.reduce_into(&count[..], SystemOperation::sum());
        return Ok(());
    }
    let measured: Vec<f64> = tot.iter().zip(&totw).map(|(a, w)| if *w > 0. { a / w } else { f64::NAN }).collect();

    // Model profiles from LOLA facets around the sub-radar point.
    let terrain = Terrain::open(Path::new(&std::env::var_os("LOLA_DEM_DIR").ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required"))?))?;
    let law = read_vec(&hdf5::File::open(&law_path)?, "parameters")?;
    ensure!(law.len() == 90);
    let half = 3 * SUB * 4; // +-3 us of response
    let h = response(half);
    let fine_s = 1. / (FS * SUB as f64);
    let (step, extent) = (0.4, 150.);
    let m = (2. * extent / step) as usize + 1;
    let mut model = vec![0f64; nbins * nfine];
    let mut tdot = vec![0f64; nbins];
    let mut fcacc = vec![0f64; nbins];
    let mut tmid = vec![0f64; nbins];
    for bin in 0..nbins {
        let t = (bin as f64 + 0.5) * bin_s;
        tmid[bin] = epoch + t;
        let dh = 2.;
        tdot[bin] = (tref(t + dh) - tref(t - dh)) / (2. * dh);
        fcacc[bin] = FC * (tref(t + dh) - 2. * tref(t) + tref(t - dh)) / (dh * dh);
        let s: V = [view[0].at(t), view[1].at(t), view[2].at(t)];
        let u = unit(s);
        let e1 = unit(cross(if u[2].abs() < 0.9 { [0., 0., 1.] } else { [1., 0., 0.] }, u));
        let e2 = cross(u, e1);
        let near = norm(s) - R;
        let pts: Vec<V> = (0..m * m)
            .map(|q| {
                let (x, y) = (-extent + (q % m) as f64 * step, -extent + (q / m) as f64 * step);
                terrain.point(mul(unit(add(mul(u, R), add(mul(e1, x), mul(e2, y)))), R))
            })
            .collect();
        let mut raw_model = vec![0f64; nfine];
        for iy in 0..m - 1 {
            for ix in 0..m - 1 {
                let p = pts[iy * m + ix];
                let n = cross(sub(pts[iy * m + ix + 1], p), sub(pts[(iy + 1) * m + ix], p));
                let area = norm(n);
                let c = add(p, mul(add(sub(pts[iy * m + ix + 1], p), sub(pts[(iy + 1) * m + ix], p)), 0.5));
                let los = sub(s, c);
                let mu = dot(n, los) / (area * norm(los));
                if mu <= 0. {
                    continue;
                }
                let tau = 2. * (norm(los) - near) / LIGHT;
                let x = tau / fine_s + (pre as usize * SUB) as f64;
                let j = x.floor();
                if j < 0. || j as usize + 1 >= nfine {
                    continue;
                }
                let w = area * scatter::law(mu.acos().to_degrees(), &law);
                let f = x - j;
                raw_model[j as usize] += w * (1. - f);
                raw_model[j as usize + 1] += w * f;
            }
        }
        for k in 0..nfine {
            let mut v = 0.;
            for (o, hv) in h.iter().enumerate() {
                let src = k as i64 + half as i64 - o as i64;
                if (0..nfine as i64).contains(&src) {
                    v += hv * raw_model[src as usize];
                }
            }
            model[bin * nfine + k] = v;
        }
    }

    // Fit A * model(tau - s) + B per bin.
    let x0 = pre as f64 * SUB as f64;
    let (lo, hi) = ((x0 + fit_us.0 * 1e-6 / fine_s) as usize, (x0 + fit_us.1 * 1e-6 / fine_s) as usize);
    let shifted = |mo: &[f64], k: usize, s: f64| -> f64 {
        let x = k as f64 - s;
        let j = x.floor();
        if j < 0. || j as usize + 1 >= mo.len() {
            return 0.;
        }
        let f = x - j;
        mo[j as usize] * (1. - f) + mo[j as usize + 1] * f
    };
    let solve = |me: &[f64], mo: &[f64], s: f64| -> (f64, f64, f64) {
        let (mut sg, mut sgg, mut sm, mut sgm, mut smm, mut n) = (0., 0., 0., 0., 0., 0.);
        for k in lo..hi {
            if !me[k].is_finite() {
                continue;
            }
            let g = shifted(mo, k, s);
            sg += g;
            sgg += g * g;
            sm += me[k];
            sgm += g * me[k];
            smm += me[k] * me[k];
            n += 1.;
        }
        let det = n * sgg - sg * sg;
        let a = (n * sgm - sg * sm) / det;
        let b = (sm - a * sg) / n;
        let rss = smm - 2. * a * sgm - 2. * b * sm + a * a * sgg + 2. * a * b * sg + b * b * n;
        (rss, a, b)
    };
    let mut shift = vec![f64::NAN; nbins];
    let mut amp = vec![f64::NAN; nbins];
    let mut floor = vec![f64::NAN; nbins];
    for bin in 0..nbins {
        if totc[bin] < 10. {
            continue;
        }
        let me = &measured[bin * nfine..(bin + 1) * nfine];
        let mo = &model[bin * nfine..(bin + 1) * nfine];
        let span = (8e-6 / fine_s) as i64;
        let mut best = (f64::MAX, 0.);
        for si in -span..=span {
            let r = solve(me, mo, si as f64).0;
            if r < best.0 {
                best = (r, si as f64);
            }
        }
        let mut s = best.1;
        let mut d = 0.5;
        for _ in 0..30 {
            let (rm, r0, rp) = (solve(me, mo, s - d).0, solve(me, mo, s).0, solve(me, mo, s + d).0);
            if rm < r0 {
                s -= d;
            } else if rp < r0 {
                s += d;
            } else {
                d *= 0.5;
            }
        }
        let (_, a, b) = solve(me, mo, s);
        shift[bin] = s * fine_s;
        amp[bin] = a;
        floor[bin] = b;
    }

    // Least-squares fits of s(t): offset + dt*tdot, and offset + dt*tdot + linear time.
    let ok: Vec<usize> = (0..nbins).filter(|&b| shift[b].is_finite() && amp[b] > 0.).collect();
    let lsq = |cols: &dyn Fn(usize) -> Vec<f64>| -> (Vec<f64>, Vec<f64>, f64) {
        let k = cols(ok[0]).len();
        let mut a = vec![vec![0.; k]; k];
        let mut y = vec![0.; k];
        for &b in &ok {
            let x = cols(b);
            for i in 0..k {
                for j in 0..k {
                    a[i][j] += x[i] * x[j];
                }
                y[i] += x[i] * shift[b];
            }
        }
        let inv = invert(a);
        let p: Vec<f64> = (0..k).map(|i| (0..k).map(|j| inv[i][j] * y[j]).sum()).collect();
        let rss: f64 = ok.iter().map(|&b| (shift[b] - cols(b).iter().zip(&p).map(|(x, q)| x * q).sum::<f64>()).powi(2)).sum();
        let s2 = rss / (ok.len() - k) as f64;
        let err = (0..k).map(|i| (inv[i][i] * s2).sqrt()).collect();
        (p, err, s2.sqrt())
    };
    println!("{} bins of {} s with data; pulses per bin median {}", ok.len(), bin_s, {
        let mut c: Vec<f64> = ok.iter().map(|&b| totc[b]).collect();
        c.sort_by(f64::total_cmp);
        c[c.len() / 2]
    });
    let (p, e, r) = lsq(&|b| vec![1., tdot[b]]);
    println!("s = c + dt*tdot: c = {:.4} +- {:.4} us, dt = {:+.4} +- {:.4} s, rms {:.4} us", p[0] * 1e6, e[0] * 1e6, p[1], e[1], r * 1e6);
    let (p, e, r) = lsq(&|b| vec![1., tdot[b], (tmid[b] - epoch - 7200.) / 3600.]);
    println!(
        "s = c + dt*tdot + g*(t-mid): c = {:.4} us, dt = {:+.4} +- {:.4} s, g = {:+.4} +- {:.4} us/h ({:+.2} TECU/h as group delay), rms {:.4} us",
        p[0] * 1e6, p[1], e[1], p[2] * 1e6, e[2] * 1e6, p[2] * 1e6 / 0.01388, r * 1e6
    );
    for &b in ok.iter().step_by((ok.len() / 24).max(1)) {
        println!("  {} s = {:+8.4} us  tdot = {:+7.4} us/s  A = {:.3e} B = {:.3e} pulses {}", &stamp(tmid[b])[11..19], shift[b] * 1e6, tdot[b] * 1e6, amp[b], floor[b], totc[b]);
    }

    let f = hdf5::File::create(&args[2])?;
    save_vec(&f, "utc_s", &tmid)?;
    save_vec(&f, "delay_error_s", &shift)?;
    save_vec(&f, "amplitude", &amp)?;
    save_vec(&f, "floor", &floor)?;
    save_vec(&f, "pulses", &totc)?;
    save_vec(&f, "tdot", &tdot)?;
    save_vec(&f, "fc_tddot_hz_per_s", &fcacc)?;
    save_vec(&f, "profile_delay_s", &(0..nfine).map(|k| (k as f64 - x0) * fine_s).collect::<Vec<_>>())?;
    f.new_dataset::<f64>().shape((nbins, nfine)).create("measured_profile")?.write_raw(&measured)?;
    f.new_dataset::<f64>().shape((nbins, nfine)).create("model_profile")?.write_raw(&model)?;
    save_vec(&f, "fit_window_s", &[fit_us.0 * 1e-6, fit_us.1 * 1e-6])?;
    text(&f, "reference", "Delay relative to tau_centre(t) - 2R/c at the header time (no time-tag offset, no delay bias); DE440s/MOON_ME geometry as in sector-states.h5; R = 1737.4 km.")?;
    text(&f, "model", "LOLA LDEM_64 facets on a 0.4 km gnomonic grid within 150 km of the sub-radar point; exact two-way range difference; measured angular scattering law at local incidence times facet area; convolved with the power point response of the 4 MHz inverse filter (outer 10% half-band cosine taper). Fit A*model(tau-s)+B.")?;
    Ok(())
}

fn invert(mut a: Vec<Vec<f64>>) -> Vec<Vec<f64>> {
    let k = a.len();
    let mut inv: Vec<Vec<f64>> = (0..k).map(|i| (0..k).map(|j| if i == j { 1. } else { 0. }).collect()).collect();
    for c in 0..k {
        let p = (c..k).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap();
        a.swap(c, p);
        inv.swap(c, p);
        let d = a[c][c];
        for j in 0..k {
            a[c][j] /= d;
            inv[c][j] /= d;
        }
        for r in 0..k {
            if r != c {
                let f = a[r][c];
                for j in 0..k {
                    a[r][j] -= f * a[c][j];
                    inv[r][j] -= f * inv[c][j];
                }
            }
        }
    }
    inv
}
