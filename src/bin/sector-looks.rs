//! Sector-focused delay-Doppler looks of the whole disc, the 27 November 2026 sector method
//! (all-sector-rd, plot-all-sectors) on the echo shards of a product root, mapped onto the
//! Moon-fixed equal-area north/south hemisphere maps.
//!
//! mpirun -np N sector-looks ROOT OUT_DIR --law LAW_H5 [--window START END] [--look-seconds L]
//!     [--step S] [--bin-us B] [--sectors K] [--time-offset T] [--delay-bias D]
//!     [--pulse-mask MASK_H5] [--phase PHASE_H5] [--map-km M] [--only-look J]
//!
//! Looks of L seconds (default 1800) start every S seconds (default 300) inside the window
//! (seconds after the experiment epoch; default the whole experiment). Rank r processes looks
//! r, r + N, ...; one rank per look is intended.
//!
//! Per pulse (geometry at pulse time + T, echo delay + D): the Moon centre's delay sample is
//! aligned and its carrier phase 2 pi (fc (tau0 - 2.4) + fd delay) is removed, with the
//! removed fast-time Doppler fd applied at the delay of every bin; the optional common phase
//! (--phase, e.g. the ionospheric TEC estimate) is added. The complex echo is summed in bins of
//! B microseconds (default 2: 300 m) from 11.8 ms before to 0.2 ms after the centre delay.
//! Each pulse is multiplied by sin(elevation)^-1.37 and, per range bin, by the empirical
//! scattering-law amplitude sqrt(law(45 deg)/law(theta)) of the bin's incidence angle
//! (LAW_H5: model_relative_scattering of the per-experiment native fit).
//!
//! Sectors: K (default 9) normalized-Doppler centres q = -0.9 ... 0.9 on each side (north,
//! south) of the Doppler equator. The Doppler equator, the normalized Doppler direction e and the
//! half Doppler span come from a least-squares fit of the Doppler of visible points (fdop = a.x)
//! at the look's middle. For every range bin (depth behind the leading edge at the look's middle,
//! from -20 km to the limb), the focal point is the sphere point at that depth with normalized
//! Doppler q on the sector's side. Its exact delay track tau_k(t) (CSPICE frames, Chebyshev per
//! 600 s block) gives the range migration (bins resampled linearly at tau_k(t) - tau0(t), divided
//! by sqrt((1-w)^2 + w^2) so uncorrelated bins keep their expected power at any weight w) and the
//! phase 2 pi fc (tau_k(t) - tau0(t) - s_k (t - mid)), s_k being the track's rate at the middle,
//! so the focal point stays at its own Doppler -fc s_k. Hann window over the look, FFT per range
//! bin; power is averaged incoherently into 1 km x 5 mHz cells.
//!
//! Noise per 1 km range bin: median over Doppler |f| >= 6.5 Hz, corrected for the averaged
//! (gamma) cell statistics. Maps: every visible cell of the Moon-fixed Lambert azimuthal
//! equal-area grid (centre 0 E 0 N, M km cells, default 6) takes the sector whose centre q is
//! nearest its own normalized Doppler (|q| <= 0.94), the power at its own depth and Doppler at
//! the look's middle, and is divided by its spherical cell area in range and Doppler (single
//! hemisphere, analytic Jacobian of slant range and the fitted Doppler gradient). Stored value:
//! (power - local floor) / receiver noise per square kilometre, in dB. The local floor (median
//! over |f| >= 6.5 Hz) holds the receiver noise and the leakage of the bright central echo across
//! Doppler; the receiver noise is that floor divided by the law power gain beyond the limb, so
//! the law flattening is kept (the reference noise of the 27 November maps). Sphere of 1737.4 km; no terrain model.
//!
//! Writes OUT_DIR/look-NNN.h5 (maps and metadata) and OUT_DIR/look-NNN-sectors.h5 (sector
//! powers, noise, focus tracks).
use anyhow::{bail, ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    interp, is_masked, read_pulse_mask, read_vec, save_vec,
    scattering::EmpiricalProfile,
    spice::{add, mul, norm, V},
    text, Experiment, LIGHT,
};
use mpi::traits::*;
use num_complex::{Complex32, Complex64 as C};
use rustfft::FftPlanner;
use std::path::{Path, PathBuf};

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: V) -> V {
    mul(a, 1. / norm(a))
}
/// Moon-to-radar unit vector in MOON_ME from the antisymmetric delay of +-R along each axis.
fn view(f: &Frame, ipp: f64) -> V {
    let mut u = [0.; 3];
    for i in 0..3 {
        let mut e = [0.; 3];
        e[i] = R;
        let d = f.delay_with_ipp(e, ipp) - f.delay_with_ipp(mul(e, -1.), ipp);
        u[i] = -LIGHT * d / (4. * R);
    }
    unit(u)
}

struct Opts {
    law: PathBuf,
    window: Option<(f64, f64)>,
    look_s: f64,
    step_s: f64,
    bin_us: f64,
    sectors: usize,
    time_offset: f64,
    delay_bias: f64,
    mask: Option<PathBuf>,
    phase: Option<PathBuf>,
    map_km: f64,
    only: Option<usize>,
}

fn main() -> Result<()> {
    let universe = mpi::initialize().expect("initialize MPI");
    let world = universe.world();
    let a: Vec<String> = std::env::args().collect();
    let mut o = Opts { law: PathBuf::new(), window: None, look_s: 1800., step_s: 300., bin_us: 2., sectors: 9, time_offset: 0., delay_bias: 0., mask: None, phase: None, map_km: 6., only: None };
    let mut pos = Vec::new();
    let mut i = 1;
    let parsed: Result<()> = (|| {
        while i < a.len() {
            let v = |k: usize| a.get(i + k).cloned().ok_or_else(|| anyhow::anyhow!("{} needs a value", a[i]));
            let mut used = 2;
            match a[i].as_str() {
                "--law" => o.law = v(1)?.into(),
                "--window" => {
                    o.window = Some((v(1)?.parse()?, v(2)?.parse()?));
                    used = 3;
                }
                "--look-seconds" => o.look_s = v(1)?.parse()?,
                "--step" => o.step_s = v(1)?.parse()?,
                "--bin-us" => o.bin_us = v(1)?.parse()?,
                "--sectors" => o.sectors = v(1)?.parse()?,
                "--time-offset" => o.time_offset = v(1)?.parse()?,
                "--delay-bias" => o.delay_bias = v(1)?.parse()?,
                "--pulse-mask" => o.mask = Some(v(1)?.into()),
                "--phase" => o.phase = Some(v(1)?.into()),
                "--map-km" => o.map_km = v(1)?.parse()?,
                "--only-look" => o.only = Some(v(1)?.parse()?),
                x if x.starts_with("--") => bail!("unknown option {x}"),
                _ => {
                    pos.push(a[i].clone());
                    used = 1;
                }
            }
            i += used;
        }
        ensure!(pos.len() == 2 && !o.law.as_os_str().is_empty(), "usage: sector-looks ROOT OUT_DIR --law LAW_H5 [options]");
        ensure!(o.sectors >= 2, "at least two sectors");
        Ok(())
    })();
    if let Err(e) = parsed {
        if world.rank() == 0 {
            eprintln!("{e:#}");
        }
        std::process::exit(2);
    }
    if let Err(e) = run(Path::new(&pos[0]), Path::new(&pos[1]), &o, &world) {
        eprintln!("rank {}: {e:#}", world.rank());
        world.abort(1);
    }
    world.barrier();
    Ok(())
}

fn run(root: &Path, out: &Path, o: &Opts, world: &mpi::topology::SimpleCommunicator) -> Result<()> {
    let exp = Experiment::open(root)?;
    frame::set_ipp(exp.ipp_s);
    let (fc, fs, ipp, epoch, span) = (exp.carrier_hz, exp.sample_rate_hz, exp.ipp_s, exp.epoch, exp.span_s);
    std::fs::create_dir_all(out)?;
    let g5 = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&g5, "frames")?;
    ensure!(raw.len() % (13 * 36) == 0, "sector-states frames are not 13 per block");
    let blocks: Vec<Vec<Frame>> = raw.chunks_exact(13 * 36).map(|b| b.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect()).collect();
    let nblocks = blocks.len();
    let block_of = |t: f64| ((t / 600.).floor().max(0.) as usize).min(nblocks - 1);
    let xb = |t: f64, k: usize| ((t - 600. * k as f64 - 300.) / 300.).clamp(-1., 1.);
    let c0: Vec<Vec<f64>> = blocks.iter().map(|b| b.iter().map(|f| f.delay_with_ipp([0.; 3], ipp)).collect()).collect();
    let centre_coef: Vec<Vec<f64>> = c0.iter().map(|v| fit(v)).collect();
    let tau_c = |t: f64| {
        let k = block_of(t);
        eval(&centre_coef[k], xb(t, k))
    };
    // Chebyshev coefficients of delta tau(x) = tau(x) - tau(centre) in block k.
    let rel_fit = |k: usize, x: V| fit(&blocks[k].iter().zip(&c0[k]).map(|(f, c)| f.delay_with_ipp(x, ipp) - c).collect::<Vec<_>>());

    // Empirical law amplitude gain by incidence angle (0.01 degree table), as fft-patch-looks.
    let law_h = hdf5::File::open(&o.law)?;
    let prof = EmpiricalProfile::from_product(&law_h)?;
    let (amin, amax) = (prof.angle[0], *prof.angle.last().unwrap());
    let lref = prof.value(45f64.to_radians()).unwrap();
    let gains: Vec<f64> = (0..=9000).map(|i| (lref / prof.value(((i as f64 / 100.).to_radians()).clamp(amin, amax)).unwrap()).sqrt()).collect();
    let gain_of = |theta_deg: f64| {
        let x = (theta_deg * 100.).clamp(0., 9000.);
        let i = (x.floor() as usize).min(8999);
        gains[i] + (x - i as f64) * (gains[i + 1] - gains[i])
    };

    // Moon-fixed Lambert azimuthal equal-area grid, as disc-looks.
    let rho_max = 2. * R * 49f64.to_radians().sin();
    let mhalf = (rho_max / o.map_km).ceil() as i64;
    let maxis: Vec<f64> = (-mhalf..=mhalf).map(|k| k as f64 * o.map_km).collect();
    let mside = maxis.len();
    let mut mpix: Vec<(usize, V)> = Vec::new();
    for (iy, &y) in maxis.iter().enumerate() {
        for (ix, &x) in maxis.iter().enumerate() {
            let rho = (x * x + y * y).sqrt();
            if rho >= rho_max {
                continue;
            }
            let c = 2. * (rho / (2. * R)).asin();
            let (sx, sy) = if rho > 0. { (x / rho, y / rho) } else { (0., 0.) };
            mpix.push((iy * mside + ix, [R * c.cos(), R * c.sin() * sx, R * c.sin() * sy]));
        }
    }

    let (w0, w1) = o.window.unwrap_or((0., span));
    ensure!(w0 >= 0. && w1 <= span && w1 - w0 >= o.look_s, "window outside the experiment");
    let nlooks = ((w1 - w0 - o.look_s) / o.step_s + 1e-9).floor() as usize + 1;
    let mask = match &o.mask {
        Some(p) => read_pulse_mask(p)?,
        None => Vec::new(),
    };
    let correction: Option<(Vec<f64>, Vec<f64>)> = match &o.phase {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            let (t, v) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
            ensure!(t.len() == v.len() && t.len() >= 2 && t.windows(2).all(|w| w[1] > w[0]), "bad phase correction");
            Some((t, v))
        }
        None => None,
    };
    let centres: Vec<f64> = (0..o.sectors).map(|i| -0.9 + 1.8 * i as f64 / (o.sectors - 1) as f64).collect();
    let (size, rank) = (world.size() as usize, world.rank() as usize);
    let mine: Vec<usize> = match o.only {
        Some(j) => if rank == 0 { vec![j] } else { vec![] },
        None => (rank..nlooks).step_by(size).collect(),
    };
    for look in mine {
        ensure!(look < nlooks, "look {look} of {nlooks}");
        let t0 = std::time::Instant::now();
        process_look(look, w0 + o.step_s * look as f64, root, out, o, &exp, &blocks, &block_of, &xb, &tau_c, &rel_fit, &gain_of, &mpix, &maxis, &mask, &correction, &centres)?;
        eprintln!("rank {rank}: look {look} done in {:.0} s", t0.elapsed().as_secs_f64());
        let _ = (fc, fs, ipp, epoch);
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn process_look(
    look: usize,
    start: f64,
    root: &Path,
    out: &Path,
    o: &Opts,
    exp: &Experiment,
    blocks: &[Vec<Frame>],
    block_of: &dyn Fn(f64) -> usize,
    xb: &dyn Fn(f64, usize) -> f64,
    tau_c: &dyn Fn(f64) -> f64,
    rel_fit: &dyn Fn(usize, V) -> Vec<f64>,
    gain_of: &dyn Fn(f64) -> f64,
    mpix: &[(usize, V)],
    maxis: &[f64],
    mask: &[f64],
    correction: &Option<(Vec<f64>, Vec<f64>)>,
    centres: &[f64],
) -> Result<()> {
    let (fc, fs, ipp, epoch) = (exp.carrier_hz, exp.sample_rate_hz, exp.ipp_s, exp.epoch);
    let len = o.look_s;
    let mid = start + 0.5 * len;
    let nt = (len / ipp).round() as usize;
    let dn = (o.bin_us * 1e-6 * fs).round().max(1.) as usize;
    let pre = (11.8e-3 * fs).round() as i64;
    let post = (0.2e-3 * fs).round() as i64;
    let nb = ((pre + post) as usize).div_ceil(dn);
    let tw = |t: f64| t + o.time_offset;

    // 1. Centre-compensated, decimated pulses of the look and their elevation amplitude.
    let mut buf = vec![Complex32::default(); nt * nb];
    let mut have = vec![false; nt];
    let mut scan = vec![0f64; nt];
    let (mut used, mut masked) = (0usize, 0usize);
    for shard in 0..exp.echo_shards {
        let h = hdf5::File::open(root.join(&exp.echo_dir).join(format!("rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - fs).abs() < 1.);
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1] as i64;
        let (utc, gate, fd, el) = (read_vec(&h, "utc_s")?, read_vec(&h, "gate_start_s")?, read_vec(&h, "removed_doppler_hz")?, read_vec(&h, "elevation_deg")?);
        let lo = utc.partition_point(|&u| u - epoch < start);
        let hi = utc.partition_point(|&u| u - epoch < start + len);
        for row in lo..hi {
            let u = utc[row];
            let t = u - epoch;
            if is_masked(mask, u) {
                masked += 1;
                continue;
            }
            let slot = ((t - start) / ipp).round() as usize;
            if slot >= nt || have[slot] {
                continue;
            }
            let tau0 = tau_c(tw(t));
            let delay0 = tau0.rem_euclid(ipp);
            let n0 = ((delay0 + o.delay_bias - gate[row]) * fs).round() as i64;
            let (a0, b0) = ((n0 - pre).max(0), (n0 + post).min(ns));
            if b0 <= a0 {
                continue;
            }
            let v: Vec<f32> = ds.read_slice::<f32, _, ndarray::Ix2>((row, a0 as usize..b0 as usize, ..))?.into_iter().collect();
            let mut acc = vec![C::default(); nb];
            for (m, z) in v.chunks_exact(2).enumerate() {
                let b = ((a0 + m as i64) - (n0 - pre)) as usize / dn;
                if b < nb {
                    acc[b] += C::new(z[0] as f64, z[1] as f64);
                }
            }
            let extra = correction.as_ref().map_or(0., |(ct, cv)| interp(ct, cv, u));
            // Bin-centre delay relative to the centre sample: (b dn + (dn-1)/2 - pre) / fs.
            let rel0 = ((dn as f64 - 1.) / 2. - pre as f64) / fs;
            let phi0 = std::f64::consts::TAU * ((fc * (tau0 - 2.4)).rem_euclid(1.) + (fd[row] * (delay0 + rel0)).rem_euclid(1.)) + extra;
            let mut rot = C::from_polar(1., phi0);
            let step = C::from_polar(1., std::f64::consts::TAU * fd[row] * dn as f64 / fs);
            let dst = &mut buf[slot * nb..(slot + 1) * nb];
            for (d, z) in dst.iter_mut().zip(&acc) {
                let w = z * rot;
                *d = Complex32::new(w.re as f32, w.im as f32);
                rot *= step;
            }
            have[slot] = true;
            scan[slot] = el[row].to_radians().sin().max(1e-3).powf(-1.37);
            used += 1;
        }
    }
    ensure!(used > nt / 2, "look {look}: only {used} of {nt} pulses");

    // 2. Look geometry at the middle: view, Doppler gradient, equator.
    let kb = block_of(tw(mid));
    let xm = xb(tw(mid), kb);
    let u = view(&blocks[kb][6], ipp);
    let ddt = |c: &[f64], k: usize, t: f64| {
        let x = xb(t, k);
        let h = 1. / 300.;
        (eval(c, (x + h).min(1.)) - eval(c, (x - h).max(-1.))) / (300. * ((x + h).min(1.) - (x - h).max(-1.)))
    };
    let mut mfit: Vec<(usize, V, f64, f64)> = Vec::new(); // pixel, x, delta tau, Doppler at mid
    let (mut ata, mut atb) = ([[0f64; 3]; 3], [0f64; 3]);
    for (idx, xv) in mpix {
        if dot(*xv, u) <= 0. {
            continue;
        }
        let c = rel_fit(kb, *xv);
        let fdop = -fc * ddt(&c, kb, tw(mid));
        for r in 0..3 {
            atb[r] += fdop * xv[r];
            for q in 0..3 {
                ata[r][q] += xv[r] * xv[q];
            }
        }
        mfit.push((*idx, *xv, eval(&c, xm), fdop));
    }
    let det3 = |m: [[f64; 3]; 3]| m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let d0 = det3(ata);
    let grad: V = std::array::from_fn(|r| {
        let mut m = ata;
        for q in 0..3 {
            m[q][r] = atb[q];
        }
        det3(m) / d0
    });
    let aperp = add(grad, mul(u, -dot(grad, u)));
    let e = unit(aperp);
    let a_hz_km = norm(aperp);
    let mut n = unit(cross(u, e));
    if n[2] < 0. {
        n = mul(n, -1.);
    }
    // Distance to the Moon centre (km) and leading-edge delay (relative to the centre).
    let dist = tau_c(tw(mid)) * LIGHT / 2.;
    let lead_rel = eval(&rel_fit(kb, mul(u, R)), xm);
    let limb_depth = (dist * dist - R * R).sqrt() - (dist - R);
    let dx = dn as f64 / fs * LIGHT / 2.;
    let depth0 = -20.;
    let nr = ((limb_depth + 25. - depth0) / dx).ceil() as usize;
    let nrd = (limb_depth + 25. - depth0).ceil() as usize; // 1 km display bins
    let df = 1. / (nt as f64 * ipp);
    let group = ((0.005 / df).round() as usize).max(1);
    let nf = nt / group;
    let fd0 = -((nt / 2) as f64) * df + (group as f64 - 1.) / 2. * df; // centre of display cell 0
    let dfg = group as f64 * df;

    // Per-range-bin incidence gain (law) at the focal ring.
    let mu_of_depth = |depth: f64| {
        let r = (dist - R + depth).clamp(dist - R, (dist * dist - R * R).sqrt());
        (((dist - r) * (dist + r) + R * R) / (2. * dist * R)).clamp(-1., 1.)
    };
    let law_gain: Vec<f64> = (0..nr)
        .map(|k| {
            let depth = depth0 + (k as f64 + 0.5) * dx;
            let r = dist - R + depth;
            let mu = mu_of_depth(depth);
            // Incidence angle: between the surface normal and the direction to the radar.
            let p = [R * mu, R * (1. - mu * mu).max(0.).sqrt(), 0.];
            let to_radar = [dist - p[0], -p[1], 0.];
            let ci = dot(p, to_radar) / (R * norm(to_radar));
            let _ = r;
            gain_of(ci.clamp(-1., 1.).acos().to_degrees())
        })
        .collect();

    // Hann window.
    let win: Vec<f32> = (0..nt).map(|j| (0.5 - 0.5 * (std::f64::consts::TAU * (j as f64 + 0.5) / nt as f64).cos()) as f32).collect();
    let wsum: f64 = (0..nt).filter(|&j| have[j]).map(|j| (win[j] as f64 * scan[j]).powi(2)).sum();
    let mut planner = FftPlanner::<f32>::new();
    let plan = planner.plan_fft_forward(nt);
    let mut scratch = vec![Complex32::default(); plan.get_inplace_scratch_len()];
    // Blocks spanned by the look.
    let kfirst = block_of(tw(start));
    let klast = block_of(tw(start + len));
    let nsec = 2 * centres.len();
    let mut powers = vec![0f32; nsec * nrd * nf];
    let mut noises = vec![0f64; nsec * nrd];
    let mut tracks = vec![0f64; nsec * nrd];
    // Mean law power gain per 1 km display bin: dividing by the noise before this gain (the
    // reference noise, as the 27 November maps) keeps the law flattening.
    let mut g2 = vec![0f64; nrd];
    let mut g2n = vec![0f64; nrd];
    for k in 0..nr {
        let bd = ((k as f64 + 0.5) * dx).floor() as usize;
        if bd < nrd {
            g2[bd] += law_gain[k] * law_gain[k];
            g2n[bd] += 1.;
        }
    }
    for (g, c) in g2.iter_mut().zip(&g2n) {
        *g = if *c > 0. { *g / c } else { f64::NAN };
    }
    let mut cube = vec![Complex32::default(); nr * nt];
    let mut row = vec![Complex32::default(); nt];
    let kappa_per_bin = (1. / dx) * group as f64; // averaged periodogram cells per display cell
    for (s, &q) in centres.iter().enumerate() {
        for side in 0..2 {
            let sgn = if side == 0 { 1. } else { -1. };
            let si = s * 2 + side;
            // Focal points and their delay-track coefficients per block.
            let mut coefs: Vec<Vec<Vec<f64>>> = vec![Vec::with_capacity(nr); klast - kfirst + 1];
            let mut slope = vec![0f64; nr];
            let mut dmid = vec![0f64; nr];
            for k in 0..nr {
                let depth = depth0 + (k as f64 + 0.5) * dx;
                let mu = mu_of_depth(depth);
                let sq = (1. - mu * mu).max(0.).sqrt();
                let lat = add(mul(e, q), mul(n, sgn * (1. - q * q).sqrt()));
                let xk = mul(add(mul(u, mu), mul(lat, sq)), R);
                for (bi, c) in coefs.iter_mut().enumerate() {
                    c.push(rel_fit(kfirst + bi, xk));
                }
                let cm = &coefs[kb - kfirst][k];
                slope[k] = ddt(cm, kb, tw(mid));
                dmid[k] = eval(cm, xm);
            }
            // Migration- and phase-compensated cube.
            cube.iter_mut().for_each(|z| *z = Complex32::default());
            for j in 0..nt {
                if !have[j] {
                    continue;
                }
                let t = start + (j as f64 + 0.5) * ipp - 0.5 * ipp;
                let k_b = block_of(tw(t)).clamp(kfirst, klast);
                let x = xb(tw(t), k_b);
                let src = &buf[j * nb..(j + 1) * nb];
                let amp = scan[j] * win[j] as f64;
                for k in 0..nr {
                    let dt = eval(&coefs[k_b - kfirst][k], x);
                    let fb = (dt * fs + pre as f64 - (dn as f64 - 1.) / 2.) / dn as f64;
                    if fb < 0. || fb >= (nb - 1) as f64 {
                        continue;
                    }
                    let b0 = fb.floor() as usize;
                    let w = (fb - b0 as f64) as f32;
                    // Adjacent 300 m bins of diffuse echo (and noise) are uncorrelated: linear
                    // interpolation keeps (1-w)^2 + w^2 of their power, so renormalise to keep the
                    // expected power independent of the track's fractional bin position.
                    let z = (src[b0] * (1. - w) + src[b0 + 1] * w) / ((1. - w) * (1. - w) + w * w).sqrt();
                    let ph = std::f64::consts::TAU * (fc * (dt - dmid[k] - slope[k] * (t - mid))).rem_euclid(1.);
                    let g = (amp * law_gain[k]) as f32;
                    let (sn, cs) = ph.sin_cos();
                    cube[k * nt + j] = z * Complex32::new(cs as f32 * g, sn as f32 * g);
                }
            }
            // FFT per range bin; average into 1 km x 5 mHz cells.
            let mut cnt = vec![0usize; nrd];
            let pw = &mut powers[si * nrd * nf..(si + 1) * nrd * nf];
            for k in 0..nr {
                row.copy_from_slice(&cube[k * nt..(k + 1) * nt]);
                plan.process_with_scratch(&mut row, &mut scratch);
                let depth = depth0 + (k as f64 + 0.5) * dx;
                let bd = (depth - depth0).floor() as usize;
                if bd >= nrd {
                    continue;
                }
                cnt[bd] += 1;
                for c in 0..nf {
                    let mut acc = 0f64;
                    for m in 0..group {
                        let jj = (c * group + m + nt.div_ceil(2)) % nt;
                        acc += row[jj].norm_sqr() as f64;
                    }
                    pw[bd * nf + c] += (acc / (group as f64 * wsum)) as f32;
                }
                tracks[si * nrd + bd] += -fc * slope[k];
            }
            for bd in 0..nrd {
                let rowp = &mut pw[bd * nf..(bd + 1) * nf];
                if cnt[bd] == 0 {
                    rowp.iter_mut().for_each(|v| *v = f32::NAN);
                    tracks[si * nrd + bd] = f64::NAN;
                    noises[si * nrd + bd] = f64::NAN;
                    continue;
                }
                rowp.iter_mut().for_each(|v| *v /= cnt[bd] as f32);
                tracks[si * nrd + bd] /= cnt[bd] as f64;
                let mut cells: Vec<f64> = (0..nf).filter(|&c| (fd0 + c as f64 * dfg).abs() >= 6.5).map(|c| rowp[c] as f64).filter(|v| v.is_finite()).collect();
                let m = cells.len() / 2;
                let med = if cells.is_empty() { f64::NAN } else { *cells.select_nth_unstable_by(m, f64::total_cmp).1 };
                let kappa = (kappa_per_bin * cnt[bd] as f64 * dx).max(1.);
                noises[si * nrd + bd] = med * kappa / (kappa - 1. / 3.);
            }
        }
    }

    // Receiver noise before the law gain: median of bin noise / law power gain beyond the limb,
    // where no echo leaks into |f| >= 6.5 Hz (near the leading edge the bright central echo
    // leaks across all Doppler and inflates the local noise by more than an order of magnitude).
    let receiver_noise = {
        let mut v: Vec<f64> = Vec::new();
        for si in 0..nsec {
            for bd in 0..nrd {
                if depth0 + bd as f64 + 0.5 > limb_depth + 2. {
                    let r = noises[si * nrd + bd] / g2[bd];
                    if r.is_finite() && r > 0. {
                        v.push(r);
                    }
                }
            }
        }
        ensure!(v.len() > 10, "look {look}: no beyond-limb noise bins");
        let m = v.len() / 2;
        *v.select_nth_unstable_by(m, f64::total_cmp).1
    };
    // 3. Hemisphere maps: nearest sector, own depth and Doppler at the middle, per km^2.
    let mside = maxis.len();
    let mut hemi = [vec![f32::NAN; mside * mside], vec![f32::NAN; mside * mside]];
    let dvec = mul(u, dist);
    let spacing = centres[1] - centres[0];
    for (idx, xv, dtau, fdop) in &mfit {
        let mu = dot(*xv, u) / R;
        let sq = (1. - mu * mu).max(1e-12).sqrt();
        let qx = dot(*xv, e) / (R * sq);
        if qx.abs() > 0.94 {
            continue;
        }
        let side = if dot(*xv, n) >= 0. { 0 } else { 1 };
        let s = ((qx - centres[0]) / spacing).round().clamp(0., (centres.len() - 1) as f64) as usize;
        let si = s * 2 + side;
        let depth = (dtau - lead_rel) * LIGHT / 2.;
        let fbd = depth - depth0 - 0.5;
        let fcl = (fdop - fd0) / dfg;
        if fbd < 0. || fbd >= (nrd - 1) as f64 || fcl < 0. || fcl >= (nf - 1) as f64 {
            continue;
        }
        let (b0, c0) = (fbd.floor() as usize, fcl.floor() as usize);
        let (wb, wc) = (fbd - b0 as f64, fcl - c0 as f64);
        let pw = &powers[si * nrd * nf..(si + 1) * nrd * nf];
        // Power above the local floor (receiver noise and leakage), over the receiver noise.
        let snr = |b: usize, c: usize| (pw[b * nf + c] as f64 - noises[si * nrd + b]) / receiver_noise;
        let v = (1. - wb) * ((1. - wc) * snr(b0, c0) + wc * snr(b0, c0 + 1)) + wb * ((1. - wc) * snr(b0 + 1, c0) + wc * snr(b0 + 1, c0 + 1));
        // Cell area (km^2) of 1 km x dfg Hz: |grad r x grad f| on the tangent plane.
        let xh = unit(*xv);
        let tang = |g: V| add(g, mul(xh, -dot(g, xh)));
        let gr = tang(unit(add(*xv, mul(dvec, -1.))));
        let gf = tang(grad);
        let jac = dot(cross(gr, gf), xh).abs();
        if !v.is_finite() || jac <= 0. {
            continue;
        }
        let area = 1. * dfg / jac;
        hemi[side][*idx] = (10. * (v / area).max(1e-12).log10()) as f32;
    }

    // 4. Products.
    let f = hdf5::File::create(out.join(format!("look-{look:03}.h5")))?;
    f.new_dataset::<f32>().shape([mside, mside]).create("map_north_db")?.write_raw(&hemi[0])?;
    f.new_dataset::<f32>().shape([mside, mside]).create("map_south_db")?.write_raw(&hemi[1])?;
    save_vec(&f, "map_axis_km", maxis)?;
    save_vec(&f, "utc_look_start_end_s", &[epoch + start, epoch + start + len])?;
    save_vec(&f, "view_mid", &u)?;
    save_vec(&f, "normalized_doppler_direction", &e)?;
    save_vec(&f, "doppler_equator_normal", &n)?;
    save_vec(&f, "doppler_gradient_hz_per_km", &grad)?;
    save_vec(&f, "sector_centres_normalized_doppler", centres)?;
    save_vec(&f, "pulses_used_masked", &[used as f64, masked as f64])?;
    save_vec(&f, "time_offset_s", &[o.time_offset])?;
    save_vec(&f, "delay_bias_s", &[o.delay_bias])?;
    save_vec(&f, "phase_correction_applied", &[if o.phase.is_some() { 1. } else { 0. }])?;
    save_vec(&f, "decimation_bin_s", &[dn as f64 / fs])?;
    save_vec(&f, "half_doppler_span_coefficient_hz_per_km", &[a_hz_km])?;
    save_vec(&f, "receiver_noise_power", &[receiver_noise])?;
    text(&f, "law_file", &o.law.to_string_lossy())?;
    text(&f, "map_projection", "Lambert azimuthal equal-area on the 1737.4 km sphere, centred on 0 E 0 N of MOON_ME; x east, y north (km). map_north/south_db: sector-focused power above the local floor (median over |f| >= 6.5 Hz: receiver noise and central-echo leakage), over the receiver noise before the law gain (beyond-limb bins), per square kilometre (dB), each cell from the sector nearest its normalized Doppler, at its own depth and Doppler at the look's middle; single-hemisphere spherical cell area of 1 km x 5 mHz. No terrain model.")?;
    text(&f, "processing", "Per pulse: Moon-centre delay alignment and carrier phase removal, removed fast-time Doppler applied per bin delay, optional common phase (TEC), boxcar decimation; sin(elevation)^-1.37 amplitude; empirical-law amplitude sqrt(law(45)/law(theta)) per range bin. Per sector (normalized Doppler q, north/south of the Doppler equator): focal point per range bin, exact CSPICE delay track, linear range resampling along the track (power-renormalised for uncorrelated bins), phase 2 pi fc (dtau - dtau_mid - s (t - mid)); Hann window over the look; FFT per bin; power averaged into 1 km x 5 mHz; noise: corrected median over |f| >= 6.5 Hz.")?;
    let g = hdf5::File::create(out.join(format!("look-{look:03}-sectors.h5")))?;
    g.new_dataset::<f32>().shape([nsec, nrd, nf]).deflate(4).chunk([1, nrd.min(256), nf]).create("power")?.write_raw(&powers)?;
    g.new_dataset::<f64>().shape([nsec, nrd]).create("noise_power")?.write_raw(&noises)?;
    g.new_dataset::<f64>().shape([nsec, nrd]).create("focus_doppler_by_range_hz")?.write_raw(&tracks)?;
    save_vec(&g, "depth_behind_leading_edge_km", &(0..nrd).map(|b| depth0 + b as f64 + 0.5).collect::<Vec<_>>())?;
    save_vec(&g, "doppler_hz", &(0..nf).map(|c| fd0 + c as f64 * dfg).collect::<Vec<_>>())?;
    save_vec(&g, "sector_centres_normalized_doppler", centres)?;
    save_vec(&g, "law_power_gain_by_depth", &g2)?;
    save_vec(&g, "utc_look_start_end_s", &[epoch + start, epoch + start + len])?;
    text(&g, "sector_order", "index = 2 * sector + side; side 0 north, 1 south of the Doppler equator")?;
    Ok(())
}
