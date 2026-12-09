//! Unfocused low-resolution delay-Doppler looks of the whole lunar disc, mapped onto the disc as
//! seen from the radar.
//!
//! disc-looks ROOT OUT_DIR [--look-seconds L] [--bin-us B] [--pixel-km P] [--time-offset S]
//!     [--delay-bias D] [--pulse-mask MASK_H5] [--phase PHASE_H5]
//! --phase adds a common per-pulse phase psi(utc) (utc_s, phase_rad; e.g. the ionospheric TEC
//! estimate of tec-pipeline) after Moon-centre compensation, as fft-patch-looks --phase does.
//!
//! Every pulse is referenced to the Moon's centre: the sample of the centre's exact two-way
//! delay (sector-states frames, geometry at pulse time + S, echo position + D) is aligned, and
//! the centre's carrier phase 2 pi (fc (tau - 2.4) + fd delay) is removed, as in
//! fft-patch-looks. The complex echo is then summed in delay bins of B microseconds (default 8)
//! from 11.8 ms before to 0.2 ms after the centre delay (a boxcar low-pass and decimation).
//! Looks are Hann windows of L seconds (default 240) starting every L/2 seconds; each delay bin
//! is Fourier transformed over the pulse slots of the look (missing and masked pulses are zero).
//! No ionospheric or other phase correction is applied.
//!
//! Display: an orthographic view along the Moon-to-radar direction at the middle of the
//! observation, lunar north up (projection of the MOON_ME z axis) and lunar east to the right,
//! pixels of P km (default 4). Terrain model: sphere of radius 1737.4 km. Each pixel's exact
//! two-way delay and Doppler relative to the centre are computed at the look's mid-time from the
//! same frames (Chebyshev fit per 600 s block, Doppler -fc d(delta tau)/dt), and the look's
//! power is interpolated bilinearly in delay bin and Doppler. North and south points with the
//! same delay and Doppler (mirror points about the Doppler equator) receive the same value:
//! this is the unresolved N-S ambiguity, not an error.
//! Noise power per delay bin is the median over Doppler |f| >= 6.5 Hz divided by ln 2, and
//! is subtracted. The stored value is the noise-free power divided by the mean over the disc
//! pixels of the same delay bin (radial brightness removed), in dB.
//! --map-km M sets the cell of the Moon-fixed equal-area hemisphere maps (default 6 km).
//! Writes OUT_DIR/look-NNN.h5: map_north_excess_db and map_south_excess_db (Lambert azimuthal
//! equal-area, centred on 0 E 0 N, axis map_axis_km), range_doppler_snr (delay bin x Doppler, the unmapped image over the
//! per-bin noise, axes range_doppler_delay_from_centre_s and range_doppler_doppler_hz),
//! power_ratio_db (ny x nx, NaN off the visible disc),
//! east_km, north_km, utc_look_start_end_s, view_mid, east_axis, north_axis.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    interp, is_masked, read_pulse_mask, read_vec, save_vec, text,
    spice::{add, mul, norm, V},
    Experiment, LIGHT,
};
use mpi::traits::*;
use num_complex::Complex64 as C;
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
    look_s: f64,
    bin_us: f64,
    pixel_km: f64,
    time_offset: f64,
    delay_bias: f64,
    mask: Option<PathBuf>,
    phase: Option<PathBuf>,
    map_km: f64,
}

fn main() -> Result<()> {
    let universe = mpi::initialize().expect("initialize MPI");
    let world = universe.world();
    let a: Vec<String> = std::env::args().collect();
    let mut o = Opts { look_s: 240., bin_us: 8., pixel_km: 4., time_offset: 0., delay_bias: 0., mask: None, phase: None, map_km: 6. };
    let mut pos = Vec::new();
    let mut i = 1;
    while i < a.len() {
        let v = |i: usize| a.get(i + 1).cloned().ok_or_else(|| anyhow::anyhow!("{} needs a value", a[i]));
        match a[i].as_str() {
            "--look-seconds" => o.look_s = v(i)?.parse()?,
            "--bin-us" => o.bin_us = v(i)?.parse()?,
            "--pixel-km" => o.pixel_km = v(i)?.parse()?,
            "--time-offset" => o.time_offset = v(i)?.parse()?,
            "--delay-bias" => o.delay_bias = v(i)?.parse()?,
            "--pulse-mask" => o.mask = Some(v(i)?.into()),
            "--phase" => o.phase = Some(v(i)?.into()),
            "--map-km" => o.map_km = v(i)?.parse()?,
            _ => {
                pos.push(a[i].clone());
                i += 1;
                continue;
            }
        }
        i += 2;
    }
    if pos.len() != 2 {
        if world.rank() == 0 {
            eprintln!("usage: disc-looks ROOT OUT_DIR [--look-seconds L] [--bin-us B] [--pixel-km P] [--time-offset S] [--delay-bias D] [--pulse-mask MASK_H5]");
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
    // Chebyshev x of time t (s after epoch) in block k.
    let block_of = |t: f64| ((t / 600.).floor().max(0.) as usize).min(nblocks - 1);
    let xb = |t: f64, k: usize| ((t - 600. * k as f64 - 300.) / 300.).clamp(-1., 1.);
    let centre_coef: Vec<Vec<f64>> = blocks.iter().map(|b| fit(&b.iter().map(|f| f.delay_with_ipp([0.; 3], ipp)).collect::<Vec<_>>())).collect();
    let tau_c = |t: f64| {
        let k = block_of(t);
        eval(&centre_coef[k], xb(t, k))
    };

    // Display frame from the middle block's middle frame.
    let mid_block = &blocks[nblocks / 2];
    let um = view(&mid_block[6], ipp);
    let north = unit(add([0., 0., 1.], mul(um, -um[2])));
    let east = unit(cross(north, um));
    let half = (R / o.pixel_km).ceil() as i64 + 2;
    let axis: Vec<f64> = (-half..=half).map(|k| k as f64 * o.pixel_km).collect();
    let nside = axis.len();
    let mut pix: Vec<(usize, V)> = Vec::new();
    for (iy, &q) in axis.iter().enumerate() {
        for (ix, &p) in axis.iter().enumerate() {
            let s = R * R - p * p - q * q;
            if s > 0. {
                pix.push((iy * nside + ix, add(add(mul(east, p), mul(north, q)), mul(um, s.sqrt()))));
            }
        }
    }

    // Moon-fixed Lambert azimuthal equal-area grid centred on 0 E, 0 N (MOON_ME +x), reaching
    // 98 degrees from the centre so the librating limb stays inside.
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

    // Looks and this rank's contiguous share.
    let len = o.look_s;
    let nlooks = ((span - len) / (0.5 * len)).floor() as usize + 1;
    let (size, rank) = (world.size() as usize, world.rank() as usize);
    let (k0, k1) = (rank * nlooks / size, (rank + 1) * nlooks / size);
    if k0 == k1 {
        return Ok(());
    }
    let (t_lo, t_hi) = (0.5 * len * k0 as f64, 0.5 * len * (k1 - 1) as f64 + len);
    let nslot = ((t_hi - t_lo) / ipp).round() as usize + 1;
    let dn = (o.bin_us * 1e-6 * fs).round().max(1.) as usize;
    let pre = (11.8e-3 * fs).round() as i64;
    let post = (0.2e-3 * fs).round() as i64;
    let nb = ((pre + post) as usize).div_ceil(dn);

    // Decimated, centre-compensated echoes of this rank's time range.
    let mask = match &o.mask {
        Some(p) => read_pulse_mask(p)?,
        None => Vec::new(),
    };
    // Optional common per-pulse phase (utc_s, phase_rad), e.g. the ionospheric TEC estimate, added
    // to every compensated pulse exactly as fft-patch-looks --phase does.
    let correction: Option<(Vec<f64>, Vec<f64>)> = match &o.phase {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            let (t, v) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
            ensure!(t.len() == v.len() && t.len() >= 2 && t.windows(2).all(|w| w[1] > w[0]), "bad phase correction");
            Some((t, v))
        }
        None => None,
    };
    let mut buf = vec![C::default(); nslot * nb];
    let mut have = vec![false; nslot];
    let (mut used, mut masked) = (0usize, 0usize);
    for shard in 0..exp.echo_shards {
        let h = hdf5::File::open(root.join(&exp.echo_dir).join(format!("rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - fs).abs() < 1.);
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1] as i64;
        let (utc, gate, fd) = (read_vec(&h, "utc_s")?, read_vec(&h, "gate_start_s")?, read_vec(&h, "removed_doppler_hz")?);
        for (row, &u) in utc.iter().enumerate() {
            let t = u - epoch;
            if !(t_lo..t_hi).contains(&t) || !(0. ..span).contains(&t) {
                continue;
            }
            if is_masked(&mask, u) {
                masked += 1;
                continue;
            }
            let slot = ((t - t_lo) / ipp).round() as usize;
            if slot >= nslot {
                continue;
            }
            let tau0 = tau_c(t + o.time_offset);
            let delay0 = tau0.rem_euclid(ipp);
            let n0 = ((delay0 + o.delay_bias - gate[row]) * fs).round() as i64;
            let (a0, b0) = ((n0 - pre).max(0), (n0 + post).min(ns));
            if b0 <= a0 {
                continue;
            }
            let v: Vec<f32> = ds.read_slice::<f32, _, ndarray::Ix2>((row, a0 as usize..b0 as usize, ..))?.into_iter().collect();
            let extra = correction.as_ref().map_or(0., |(ct, cv)| interp(ct, cv, u));
            let phi0 = std::f64::consts::TAU * (fc * (tau0 - 2.4) + fd[row] * delay0).rem_euclid(1.) + extra;
            let rot = C::from_polar(1., phi0);
            let dst = &mut buf[slot * nb..(slot + 1) * nb];
            for (m, z) in v.chunks_exact(2).enumerate() {
                let b = ((a0 + m as i64) - (n0 - pre)) as usize / dn;
                if b < nb {
                    dst[b] += C::new(z[0] as f64, z[1] as f64);
                }
            }
            for z in dst.iter_mut() {
                *z *= rot;
            }
            have[slot] = true;
            used += 1;
        }
    }
    eprintln!("rank {rank}: looks {k0}..{k1}, {used} pulses decimated into {nb} bins of {dn} samples ({masked} masked)");

    // Pixel delay/Doppler per block (Chebyshev coefficients of delta tau).
    let mut cache: std::collections::HashMap<usize, Vec<Vec<f64>>> = std::collections::HashMap::new();
    let mut mcache: std::collections::HashMap<usize, Vec<Vec<f64>>> = std::collections::HashMap::new();
    let nfft = (len / ipp).round() as usize;
    let mut planner = FftPlanner::<f64>::new();
    let plan = planner.plan_fft_forward(nfft);
    let df = 1. / (nfft as f64 * ipp);
    for k in k0..k1 {
        let start = 0.5 * len * k as f64;
        let mid = start + 0.5 * len;
        let s0 = ((start - t_lo) / ipp).round() as usize;
        // Delay-Doppler power, [bin][doppler index].
        let mut pw = vec![0f64; nb * nfft];
        let mut col = vec![C::default(); nfft];
        let mut wsum = 0.;
        for j in 0..nfft {
            if s0 + j < nslot && have[s0 + j] {
                let w = 0.5 - 0.5 * (std::f64::consts::TAU * (j as f64 + 0.5) / nfft as f64).cos();
                wsum += w * w;
            }
        }
        for b in 0..nb {
            for (j, c) in col.iter_mut().enumerate() {
                let s = s0 + j;
                *c = if s < nslot && have[s] {
                    let w = 0.5 - 0.5 * (std::f64::consts::TAU * (j as f64 + 0.5) / nfft as f64).cos();
                    buf[s * nb + b] * w
                } else {
                    C::default()
                };
            }
            plan.process(&mut col);
            for (j, c) in col.iter().enumerate() {
                pw[b * nfft + j] = c.norm_sqr() / wsum.max(1e-30);
            }
        }
        // Noise per bin: median power over |f| >= 6.5 Hz divided by ln 2 (the mean of an
        // exponentially distributed periodogram). The median ignores the few cells reached by the
        // bright limb, which spreads past +-5.5 Hz far beyond the leading edge.
        let mut noise = vec![0f64; nb];
        let mut cells: Vec<f64> = Vec::with_capacity(nfft);
        for b in 0..nb {
            cells.clear();
            for j in 0..nfft {
                let f = if j < nfft / 2 { j as f64 } else { j as f64 - nfft as f64 } * df;
                if f.abs() >= 6.5 {
                    cells.push(pw[b * nfft + j]);
                }
            }
            noise[b] = if cells.is_empty() {
                0.
            } else {
                let m = cells.len() / 2;
                *cells.select_nth_unstable_by(m, f64::total_cmp).1 / std::f64::consts::LN_2
            };
        }
        let kb = block_of(mid + o.time_offset);
        let coefs = cache.entry(kb).or_insert_with(|| {
            let c0: Vec<f64> = blocks[kb].iter().map(|f| f.delay_with_ipp([0.; 3], ipp)).collect();
            pix.iter().map(|(_, x)| fit(&blocks[kb].iter().zip(&c0).map(|(f, c)| f.delay_with_ipp(*x, ipp) - c).collect::<Vec<_>>())).collect()
        });
        let u_now = view(&blocks[kb][6], ipp);
        let x = xb(mid + o.time_offset, kb);
        let h = 30.;
        let mut val = vec![f64::NAN; nside * nside];
        let mut bin_of = vec![usize::MAX; nside * nside];
        for ((idx, xv), c) in pix.iter().zip(coefs.iter()) {
            if dot(*xv, u_now) <= 0. {
                continue;
            }
            let dtau = eval(c, x);
            let fdop = -fc * (eval(c, (x + h / 300.).min(1.)) - eval(c, (x - h / 300.).max(-1.))) / (300. * ((x + h / 300.).min(1.) - (x - h / 300.).max(-1.)));
            let fb = (dtau * fs + pre as f64) / dn as f64 - 0.5;
            if fb < 0. || fb >= (nb - 1) as f64 {
                continue;
            }
            let fj = (fdop / df).rem_euclid(nfft as f64);
            let (b0, j0) = (fb.floor() as usize, fj.floor() as usize);
            let (wb, wj) = (fb - b0 as f64, fj - j0 as f64);
            let j1 = (j0 + 1) % nfft;
            let p = |b: usize, j: usize| pw[b * nfft + j] - noise[b];
            let v = (1. - wb) * ((1. - wj) * p(b0, j0) + wj * p(b0, j1)) + wb * ((1. - wj) * p(b0 + 1, j0) + wj * p(b0 + 1, j1));
            val[*idx] = v;
            bin_of[*idx] = if wb < 0.5 { b0 } else { b0 + 1 };
        }
        // Divide by the disc mean of each delay bin.
        let mut sum = vec![0f64; nb];
        let mut cnt = vec![0f64; nb];
        for (v, &b) in val.iter().zip(&bin_of) {
            if b != usize::MAX && v.is_finite() {
                sum[b] += v;
                cnt[b] += 1.;
            }
        }
        let db: Vec<f32> = val
            .iter()
            .zip(&bin_of)
            .map(|(v, &b)| {
                if b == usize::MAX || !v.is_finite() || cnt[b] < 1. || sum[b] <= 0. {
                    f32::NAN
                } else {
                    let r = v / (sum[b] / cnt[b]);
                    (10. * r.max(1e-3).log10()) as f32
                }
            })
            .collect();
        // Hemisphere maps on the Moon-fixed equal-area grid from the power integrated
        // incoherently over blocks of fr delay bins x fq Doppler cells (about 3.6 km x 20 mHz).
        let fr = 3usize;
        let fq = ((0.02 / df).round() as usize).max(1);
        let (nba, nda) = (nb / fr, nfft / fq);
        let mut avg = vec![0f64; nba * nda];
        for ba in 0..nba {
            for ca in 0..nda {
                let mut acc = 0.;
                for b in ba * fr..(ba + 1) * fr {
                    for q in 0..fq {
                        let j = (ca * fq + q + nfft / 2) % nfft;
                        acc += pw[b * nfft + j] / noise[b].max(1e-30);
                    }
                }
                avg[ba * nda + ca] = acc / (fr * fq) as f64 - 1.;
            }
        }
        let mcoefs = mcache.entry(kb).or_insert_with(|| {
            let c0: Vec<f64> = blocks[kb].iter().map(|f| f.delay_with_ipp([0.; 3], ipp)).collect();
            mpix.iter().map(|(_, x)| fit(&blocks[kb].iter().zip(&c0).map(|(f, c)| f.delay_with_ipp(*x, ipp) - c).collect::<Vec<_>>())).collect()
        });
        // Delay and Doppler of every visible map point; the Doppler gradient across the disc
        // (least squares fdop = a.x) gives the Doppler equator, the plane through the view
        // direction and the Doppler gradient.
        let mut vis: Vec<(usize, f64, f64, V)> = Vec::new();
        let (mut ata, mut atb) = ([[0f64; 3]; 3], [0f64; 3]);
        for ((idx, xv), c) in mpix.iter().zip(mcoefs.iter()) {
            if dot(*xv, u_now) <= 0. {
                continue;
            }
            let dtau = eval(c, x);
            let fdop = -fc * (eval(c, (x + h / 300.).min(1.)) - eval(c, (x - h / 300.).max(-1.))) / (300. * ((x + h / 300.).min(1.) - (x - h / 300.).max(-1.)));
            for r in 0..3 {
                atb[r] += fdop * xv[r];
                for q in 0..3 {
                    ata[r][q] += xv[r] * xv[q];
                }
            }
            vis.push((*idx, dtau, fdop, *xv));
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
        let e_dop = unit(add(grad, mul(u_now, -dot(grad, u_now))));
        let mut n_eq = unit(cross(u_now, e_dop));
        if n_eq[2] < 0. {
            n_eq = mul(n_eq, -1.);
        }
        let mut hemi = [vec![f32::NAN; mside * mside], vec![f32::NAN; mside * mside]];
        for (idx, dtau, fdop, xv) in vis {
            let fb = ((dtau * fs + pre as f64) / dn as f64 - 0.5 - 0.5 * (fr as f64 - 1.)) / fr as f64;
            let fcl = (fdop / df + (nfft / 2) as f64 - 0.5 * (fq as f64 - 1.)) / fq as f64;
            if fb < 0. || fb >= (nba - 1) as f64 || fcl < 0. || fcl >= (nda - 1) as f64 {
                continue;
            }
            let (b0, c0) = (fb.floor() as usize, fcl.floor() as usize);
            let (wb, wc) = (fb - b0 as f64, fcl - c0 as f64);
            let a = |b: usize, c: usize| avg[b * nda + c];
            let v = (1. - wb) * ((1. - wc) * a(b0, c0) + wc * a(b0, c0 + 1)) + wb * ((1. - wc) * a(b0 + 1, c0) + wc * a(b0 + 1, c0 + 1));
            let side = if dot(xv, n_eq) >= 0. { 0 } else { 1 };
            hemi[side][idx] = (10. * v.max(1e-6).log10()) as f32;
        }
        let f = hdf5::File::create(out.join(format!("look-{k:03}.h5")))?;
        f.new_dataset::<f32>().shape([mside, mside]).create("map_north_excess_db")?.write_raw(&hemi[0])?;
        f.new_dataset::<f32>().shape([mside, mside]).create("map_south_excess_db")?.write_raw(&hemi[1])?;
        save_vec(&f, "map_axis_km", &maxis)?;
        save_vec(&f, "doppler_equator_normal", &n_eq)?;
        save_vec(&f, "view_now", &u_now)?;
        text(&f, "map_projection", "Lambert azimuthal equal-area on the 1737.4 km sphere, centred on 0 E 0 N of MOON_ME; x east, y north (km). map_north/south_excess_db: echo power over noise minus one (dB), integrated incoherently over about 3.6 km x 20 mHz, for points on the north/south side of the Doppler equator (plane through the view direction and the Doppler gradient). Unfocused: each point also carries the echo of its mirror point.")?;
        f.new_dataset::<f32>().shape([nside, nside]).create("power_ratio_db")?.write_raw(&db)?;
        for (name, v) in [("east_km", axis.clone()), ("north_km", axis.clone()), ("utc_look_start_end_s", vec![epoch + start, epoch + start + len]), ("view_mid", um.to_vec()), ("east_axis", east.to_vec()), ("north_axis", north.to_vec()), ("delay_bin_us", vec![dn as f64 / fs * 1e6]), ("doppler_resolution_hz", vec![df]), ("time_offset_s", vec![o.time_offset]), ("delay_bias_s", vec![o.delay_bias]), ("phase_correction_applied", vec![if o.phase.is_some() { 1. } else { 0. }])] {
            save_vec(&f, name, &v)?;
        }
        // The delay-Doppler image itself: power over the per-bin noise, Doppler centred on zero and
        // summed over groups of `dg` frequency cells (at most 2400 columns).
        let dg = nfft.div_ceil(2400);
        let nd = nfft / dg;
        let mut rd = vec![0f32; nb * nd];
        for b in 0..nb {
            for c in 0..nd {
                let mut acc = 0.;
                for q in 0..dg {
                    let j = (c * dg + q + nfft - nd * dg / 2) % nfft;
                    acc += pw[b * nfft + j];
                }
                rd[b * nd + c] = (acc / dg as f64 / noise[b].max(1e-30)) as f32;
            }
        }
        f.new_dataset::<f32>().shape([nb, nd]).create("range_doppler_snr")?.write_raw(&rd)?;
        let rd_dop: Vec<f64> = (0..nd).map(|c| ((c * dg) as f64 + 0.5 * (dg as f64 - 1.) - (nd * dg / 2) as f64) * df).collect();
        let rd_delay: Vec<f64> = (0..nb).map(|b| ((b as f64 + 0.5) * dn as f64 - pre as f64) / fs).collect();
        save_vec(&f, "range_doppler_doppler_hz", &rd_dop)?;
        save_vec(&f, "range_doppler_delay_from_centre_s", &rd_delay)?;
        let note = "Unfocused delay-Doppler look of the whole disc, Moon-centre motion compensation only, ionospheric phase from --phase if phase_correction_applied is 1, otherwise none; sphere R = 1737.4 km; noise-subtracted power over the disc mean of the same delay bin, dB; mirror points about the Doppler equator share a value (N-S ambiguity). range_doppler_snr [delay bin x Doppler] is the unmapped delay-Doppler power over the noise of its delay bin (Hann-windowed look, Doppler cells summed in groups), against two-way delay from the Moon centre and Doppler relative to the centre.";
        text(&f, "method", note)?;
    }
    Ok(())
}
