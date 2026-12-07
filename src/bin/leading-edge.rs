//! Leading-edge delay of the whole-Moon echo against ephemeris and LOLA topography.
//!
//! leading-edge ROOT OUT_H5 [--law LAW_H5] [--bin-seconds B] [--fit-us LO HI] [--shards N]
//!     [--echo-dir DIR] [--geometry-dir DIR] [--epoch UTC_S] [--span S] [--window-us PRE POST]
//!     [--search-us S] [--offset-us D] [--native-response]
//!
//! Every pulse's deconvolved power is accumulated on a fine grid (1/8 sample) of delay relative
//! to the predicted sphere sub-radar delay tau_ref(t) = tau_centre(t) - 2R/c (+ D), evaluated at
//! the header time with no time-tag offset, in bins of B seconds (default 60).
//! Geometry is ROOT/sector-states.h5 (consecutive 600 s blocks from the epoch), or with
//! --geometry-dir one single-block sector-states file per overlapping 600 s frame
//! (frame-*.h5); each time uses the frame whose centre is nearest. The receive interval (IPP)
//! and sample rate come from the echo shards.
//! For each bin a model profile is built from LOLA LDEM_64 facets within 150 km of the sub-radar
//! point: exact two-way range difference to the radar, the measured angular scattering law at
//! the local incidence, facet area, convolved with the power point response of the inverse
//! filter: by default the ideal 4 MHz band (flat, outer 10 % half-band cosine taper); with
//! --native-response the stored inverse_filter_response_re_im of the first shard. The measured
//! profile is fitted as A * model(tau - s) + B over --fit-us (default -6 to 20 us), giving the
//! delay error s(t) (D included).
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
use num_complex::Complex64 as C;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
#[path = "patch_support/scatter.rs"]
#[allow(dead_code)]
mod scatter;
use frame::Frame;

const R: f64 = 1737.4;
const SUB: usize = 8; // fine bins per sample

fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: V) -> V {
    mul(a, 1. / norm(a))
}

/// Chebyshev geometry per 600 s frame: (start UTC, centre-delay coefficients, view coefficients).
struct Geo(Vec<(f64, Vec<f64>, [Vec<f64>; 3])>);
impl Geo {
    fn pick(&self, t: f64) -> (&(f64, Vec<f64>, [Vec<f64>; 3]), f64) {
        let g = self.0.iter().min_by(|a, b| (t - a.0 - 300.).abs().total_cmp(&(t - b.0 - 300.).abs())).unwrap();
        (g, ((t - g.0 - 300.) / 300.).clamp(-1., 1.))
    }
    fn centre(&self, t: f64) -> f64 {
        let (g, x) = self.pick(t);
        eval(&g.1, x)
    }
    fn view(&self, t: f64) -> V {
        let (g, x) = self.pick(t);
        [eval(&g.2[0], x), eval(&g.2[1], x), eval(&g.2[2], x)]
    }
}
fn block(start: f64, frames: &[Frame], ipp: f64) -> (f64, Vec<f64>, [Vec<f64>; 3]) {
    let c = fit(&frames.iter().map(|f| f.delay_with_ipp([0.; 3], ipp)).collect::<Vec<_>>());
    let v = [0, 1, 2].map(|k| fit(&frames.iter().map(|f| f.view()[k]).collect::<Vec<_>>()));
    (start, c, v)
}

/// Power point response on the fine grid, offsets -half..=half, from a band amplitude a(f).
fn power_response(spectrum: &[(f64, C)], half: usize, fs: f64) -> Vec<f64> {
    (0..=2 * half)
        .map(|k| {
            let tau = (k as f64 - half as f64) / (fs * SUB as f64);
            spectrum.iter().map(|&(f, a)| a * C::from_polar(1., std::f64::consts::TAU * f * tau)).sum::<C>().norm_sqr()
        })
        .collect()
}
fn ideal_band(fs: f64) -> Vec<(f64, C)> {
    let n = 4000;
    let band = 0.5 * fs;
    (0..n)
        .map(|i| {
            let f = -band + (i as f64 + 0.5) * 2. * band / n as f64;
            let edge = 0.9 * band;
            let a = if f.abs() <= edge { 1. } else { 0.5 + 0.5 * (std::f64::consts::PI * (f.abs() - edge) / (band - edge)).cos() };
            (f, C::new(a, 0.))
        })
        .collect()
}
/// Spectrum of a stored time-domain point response (peak moved to zero delay).
fn stored_band(re_im: &[f64], fs: f64) -> Vec<(f64, C)> {
    let n = re_im.len() / 2;
    let x: Vec<C> = re_im.chunks_exact(2).map(|z| C::new(z[0], z[1])).collect();
    let peak = (0..n).max_by(|&i, &j| x[i].norm_sqr().total_cmp(&x[j].norm_sqr())).unwrap();
    let mut buf: Vec<C> = (0..n).map(|i| x[(i + peak) % n]).collect();
    rustfft::FftPlanner::new().plan_fft_forward(n).process(&mut buf);
    let fl = |k: usize| if k < n / 2 { k as f64 } else { k as f64 - n as f64 } * fs / n as f64;
    eprintln!("stored response: {n} samples, peak at index {peak}");
    buf.into_iter().enumerate().filter(|(_, a)| a.norm() > 1e-6 * n as f64).map(|(k, a)| (fl(k), a / n as f64)).collect()
}

fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let rank0 = world.rank() == 0;
    let args: Vec<String> = std::env::args().collect();
    ensure!(args.len() >= 3, "usage: leading-edge ROOT OUT_H5 [options]");
    let root = Path::new(&args[1]);
    let (mut law_path, mut bin_s, mut fit_us, mut nshards) = (root.join("scattering-law.h5"), 60., (-6., 20.), 128usize);
    let mut echo_dir = root.join("experiment-1652-2100/echoes");
    let mut geometry_dir: Option<std::path::PathBuf> = None;
    let mut epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6;
    let (mut span_s, mut pre_us, mut post_us, mut search_us, mut offset_us, mut native) = (14400., 20., 60., 8., 0., false);
    let mut i = 3;
    while i < args.len() {
        let v = |k: usize| -> Result<f64> { Ok(args.get(i + k).ok_or_else(|| anyhow::anyhow!("missing value"))?.parse()?) };
        match args[i].as_str() {
            "--law" => law_path = args[i + 1].clone().into(),
            "--bin-seconds" => bin_s = v(1)?,
            "--fit-us" => {
                fit_us = (v(1)?, v(2)?);
                i += 1;
            }
            "--window-us" => {
                (pre_us, post_us) = (v(1)?, v(2)?);
                i += 1;
            }
            "--shards" => nshards = v(1)? as usize,
            "--echo-dir" => echo_dir = root.join(&args[i + 1]),
            "--geometry-dir" => geometry_dir = Some(root.join(&args[i + 1])),
            "--epoch" => epoch = v(1)?,
            "--span" => span_s = v(1)?,
            "--search-us" => search_us = v(1)?,
            "--offset-us" => offset_us = v(1)?,
            "--native-response" => {
                native = true;
                i -= 1;
            }
            o => anyhow::bail!("unknown option {o}"),
        }
        i += 2;
    }
    let first = hdf5::File::open(echo_dir.join("rank-000.h5"))?;
    let fs = read_vec(&first, "sample_rate_hz")?[0];
    let ipp = read_vec(&first, "ipp_s")?[0];
    let carrier = read_vec(&first, "carrier_hz")?[0];
    let read_blocks = |p: &Path| -> Result<(Vec<f64>, Vec<Vec<Frame>>)> {
        let h = hdf5::File::open(p)?;
        let raw = read_vec(&h, "frames")?;
        ensure!(raw.len() % (13 * 36) == 0);
        let t0 = read_vec(&h, "prediction_utc_s").map(|v| v[0]).unwrap_or(epoch);
        let b: Vec<Vec<Frame>> = raw.chunks_exact(13 * 36).map(|b| b.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect()).collect();
        Ok(((0..b.len()).map(|k| t0 + 600. * k as f64).collect(), b))
    };
    let mut geo = vec![];
    match &geometry_dir {
        None => {
            let (_, b) = read_blocks(&root.join("sector-states.h5"))?;
            for (k, fr) in b.iter().enumerate() {
                geo.push(block(epoch + 600. * k as f64, fr, ipp));
            }
        }
        Some(d) => {
            let mut files: Vec<_> = std::fs::read_dir(d)?.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.extension().is_some_and(|x| x == "h5")).collect();
            files.sort();
            for p in files {
                let (t, b) = read_blocks(&p)?;
                for (t, fr) in t.iter().zip(&b) {
                    geo.push(block(*t, fr, ipp));
                }
            }
        }
    }
    let geo = Geo(geo);
    if rank0 {
        println!("fs {fs} Hz, ipp {ipp} s, {} geometry frames from {:.3} to {:.3}", geo.0.len(), geo.0[0].0, geo.0[geo.0.len() - 1].0 + 600.);
    }
    let tref = |t: f64| geo.centre(epoch + t) - 2. * R / LIGHT + offset_us * 1e-6;

    // Accumulate measured power relative to tau_ref.
    let nbins = (span_s / bin_s).ceil() as usize;
    let (pre, post) = ((pre_us * 1e-6 * fs).round() as i64, (post_us * 1e-6 * fs).round() as i64);
    let nfine = ((pre + post) as usize) * SUB + 1;
    let mut acc = vec![0f64; nbins * nfine];
    let mut wsum = vec![0f64; nbins * nfine];
    let mut count = vec![0f64; nbins];
    let mut skipped = 0usize;
    for shard in (world.rank() as usize..nshards).step_by(world.size() as usize) {
        let h = hdf5::File::open(echo_dir.join(format!("rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - fs).abs() < 1.);
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1] as i64;
        let (utc, gate) = (read_vec(&h, "utc_s")?, read_vec(&h, "gate_start_s")?);
        for (row, (&u, &g)) in utc.iter().zip(&gate).enumerate() {
            let t = u - epoch;
            if !(0. ..span_s).contains(&t) {
                continue;
            }
            let n = (tref(t).rem_euclid(ipp) - g) * fs;
            let a = n.floor() as i64 - pre;
            let b = n.ceil() as i64 + post + 1;
            if a < 0 || b > ns {
                skipped += 1;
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
    if skipped > 0 {
        eprintln!("rank {}: {skipped} pulses outside the gate, {} used", world.rank(), count.iter().sum::<f64>());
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
    let half = ((if native { 40e-6 } else { 3e-6 }) * fs * SUB as f64).round() as usize;
    let band = if native { stored_band(&read_vec(&first, "inverse_filter_response_re_im")?, fs) } else { ideal_band(fs) };
    let h = power_response(&band, half, fs);
    let fine_s = 1. / (fs * SUB as f64);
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
        fcacc[bin] = carrier * (tref(t + dh) - 2. * tref(t) + tref(t - dh)) / (dh * dh);
        let s: V = geo.view(epoch + t);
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
        let span = (search_us * 1e-6 / fine_s) as i64;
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
        shift[bin] = s * fine_s + offset_us * 1e-6;
        amp[bin] = a;
        floor[bin] = b;
    }

    // Least-squares fits of s(t): offset + dt*tdot, and offset + dt*tdot + linear time.
    let ok: Vec<usize> = (0..nbins).filter(|&b| shift[b].is_finite() && amp[b] > 0.).collect();
    for b in 0..nbins {
        if !ok.contains(&b) {
            println!("  bin {b}: pulses {} shift {:.3} us amplitude {:.3e}", totc[b], shift[b] * 1e6, amp[b]);
        }
    }
    ensure!(ok.len() > 3, "too few bins with a fit");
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
    save_vec(&f, "reference_offset_s", &[offset_us * 1e-6])?;
    save_vec(&f, "ipp_s", &[ipp])?;
    save_vec(&f, "sample_rate_hz", &[fs])?;
    text(&f, "reference", "Delay relative to tau_centre(t) - 2R/c + reference_offset_s at the header time (no time-tag offset); DE440s/MOON_ME geometry as in sector-states.h5; R = 1737.4 km. delay_error_s includes reference_offset_s.")?;
    text(&f, "model", "LOLA LDEM_64 facets on a 0.4 km gnomonic grid within 150 km of the sub-radar point; exact two-way range difference; measured angular scattering law at local incidence times facet area; convolved with the power point response of the inverse filter (ideal band with outer 10% half-band cosine taper, or the stored native response). Fit A*model(tau-s)+B.")?;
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
