//! Common-phase autofocus by maximising image sharpness at several lunar sites.
//!
//! autofocus-sharpness ROOT OUT_H5 [--phase PRIOR_H5] [--block-seconds B] [--lambda L]
//!     [--iterations N] --region LON LAT EAST_KM NORTH_KM [--region ...]
//!     [--half-km H] [--step-km S] [--time-offset S] [--delay-bias D] [--points POINTS_H5 ...]
//! --points adds one region per point of a find-points file (patch centre plus offsets).
//!
//! One pass over the echoes backprojects every pulse exactly (CSPICE Chebyshev delay per pixel,
//! LOLA surface, 64-tap fractional delay, full carrier phase, RF Jacobian filter) onto square
//! pixel regions, accumulating a complex sum per pixel per time block of B seconds. The prior
//! phase, if given, is applied to every pulse first. The unknown is one common phase psi_b per
//! block. For every region, look images I_k = sum_b c_kb exp(i psi_b) G_b (15 Hann looks of
//! 30 min, 50 percent overlap) give the multilook power Q = sum_k |I_k|^2. The objective is the
//! normalised contrast S = sum Q^2 / (sum Q)^2 of the multilook image, plus the mean single-look
//! contrast, each divided by its starting value so regions weigh equally, minus
//! L * sum (second difference of psi)^2. Misregistration between looks blurs Q and defocus
//! blurs each look, so both lower the objective. A constant and a linear trend in psi are
//! unobservable and are projected out. Optimisation is L-BFGS on the root rank.
//! The output holds the total correction (prior plus estimate) at block centres.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    resample::Sinc,
    terrain::Terrain,
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::{Complex32, Complex64 as C};
use rustfft::FftPlanner;
use std::path::{Path, PathBuf};

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;
const FC: f64 = 440e6;
const FS: f64 = 4e6;
const IPP: f64 = 0.062;
const SPAN_S: f64 = 14400.;
const LOOK_S: f64 = 1800.;

struct Region {
    lon: f64,
    lat: f64,
    east: f64,
    north: f64,
}
struct Options {
    out: PathBuf,
    prior: Option<PathBuf>,
    block_s: f64,
    lambda: f64,
    iterations: usize,
    regions: Vec<Region>,
    half_km: f64,
    step_km: f64,
    time_offset: f64,
    delay_bias: f64,
}

fn hann(t: f64, look: usize) -> f64 {
    let age = t - look as f64 * 0.5 * LOOK_S;
    if (0. ..=LOOK_S).contains(&age) {
        0.5 - 0.5 * (std::f64::consts::TAU * age / LOOK_S).cos()
    } else {
        0.
    }
}

/// Per-region data for the optimisation: g[p * nb + b] complex block sums.
struct Site {
    np: usize,
    g: Vec<Complex32>,
}

struct Problem<'a> {
    sites: &'a [Site],
    nb: usize,
    looks: Vec<Vec<(usize, f64)>>, // (block, Hann weight) per look
    lambda: f64,
    norm: Vec<(f64, Vec<f64>)>,  // starting multilook and per-look contrasts per site
}

impl Problem<'_> {
    /// Objective and gradient with respect to psi (length nb).
    fn eval(&self, psi: &[f64], want_grad: bool) -> (f64, Vec<f64>, Vec<(f64, Vec<f64>)>) {
        let nb = self.nb;
        let e: Vec<C> = psi.iter().map(|&p| C::from_polar(1., p)).collect();
        let mut grad = vec![0.; nb];
        let mut total = 0.;
        let mut contrasts = Vec::new();
        let nl = self.looks.len();
        for (si, site) in self.sites.iter().enumerate() {
            let np = site.np;
            // Look images.
            let mut img = vec![C::default(); nl * np];
            for (k, lk) in self.looks.iter().enumerate() {
                for p in 0..np {
                    let row = &site.g[p * nb..(p + 1) * nb];
                    let mut s = C::default();
                    for &(b, c) in lk {
                        let z = row[b];
                        s += e[b] * C::new(z.re as f64, z.im as f64) * c;
                    }
                    img[k * np + p] = s;
                }
            }
            let q: Vec<f64> = (0..np).map(|p| (0..nl).map(|k| img[k * np + p].norm_sqr()).sum()).collect();
            let (a, b): (f64, f64) = (q.iter().map(|v| v * v).sum(), q.iter().sum());
            let s_multi = a / (b * b);
            let mut s_looks = vec![0.; nl];
            let mut ab_looks = vec![(0., 0.); nl];
            for k in 0..nl {
                let (mut ak, mut bk) = (0., 0.);
                for p in 0..np {
                    let v = img[k * np + p].norm_sqr();
                    ak += v * v;
                    bk += v;
                }
                s_looks[k] = ak / (bk * bk);
                ab_looks[k] = (ak, bk);
            }
            let (n_multi, n_looks) = match self.norm.get(si) {
                Some((m, l)) => (*m, l.clone()),
                None => (s_multi, s_looks.clone()),
            };
            total += s_multi / n_multi + s_looks.iter().zip(&n_looks).map(|(s, n)| s / n).sum::<f64>() / nl as f64;
            contrasts.push((s_multi, s_looks.clone()));
            if !want_grad {
                continue;
            }
            // d(contrast)/d(power_p) weights.
            let wq: Vec<f64> = q.iter().map(|&qp| 2. * (qp * b - a) / (b * b * b) / n_multi).collect();
            for (k, lk) in self.looks.iter().enumerate() {
                let (ak, bk) = ab_looks[k];
                // Combined weight per pixel times conj(I_kp).
                let h: Vec<C> = (0..np)
                    .map(|p| {
                        let ikp = img[k * np + p];
                        let wl = 2. * (ikp.norm_sqr() * bk - ak) / (bk * bk * bk) / n_looks[k] / nl as f64;
                        ikp.conj() * (wq[p] + wl)
                    })
                    .collect();
                for &(bb, c) in lk {
                    let mut acc = C::default();
                    for p in 0..np {
                        let z = site.g[p * nb + bb];
                        acc += h[p] * C::new(z.re as f64, z.im as f64);
                    }
                    // d|I|^2/dpsi_b = -2 Im(conj(I) c e^{i psi_b} G_b)
                    grad[bb] += -2. * c * (acc * e[bb]).im;
                }
            }
        }
        // Smoothness penalty on second differences.
        let mut penalty = 0.;
        for b in 1..nb.saturating_sub(1) {
            let d = psi[b + 1] - 2. * psi[b] + psi[b - 1];
            penalty += d * d;
            if want_grad {
                let g = 2. * self.lambda * d;
                grad[b + 1] -= g;
                grad[b] += 2. * g;
                grad[b - 1] -= g;
            }
        }
        (total - self.lambda * penalty, grad, contrasts)
    }
}

/// Remove constant and linear components (unobservable directions).
fn project(v: &mut [f64]) {
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let tm = (n - 1.) / 2.;
    let (mut num, mut den) = (0., 0.);
    for (i, x) in v.iter().enumerate() {
        num += (i as f64 - tm) * (x - mean);
        den += (i as f64 - tm).powi(2);
    }
    let slope = num / den;
    for (i, x) in v.iter_mut().enumerate() {
        *x -= mean + slope * (i as f64 - tm);
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// L-BFGS ascent with backtracking, in the projected subspace.
fn maximise(pb: &Problem, iterations: usize) -> Vec<f64> {
    let nb = pb.nb;
    let mut x = vec![0.; nb];
    let (mut f, mut g, _) = pb.eval(&x, true);
    project(&mut g);
    let mut hist: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut step0 = 1.0;
    for it in 0..iterations {
        // Two-loop recursion for an ascent direction.
        let mut q = g.clone();
        let mut alphas = Vec::new();
        for (s, y) in hist.iter().rev() {
            let rho = 1. / dot(y, s);
            let a = rho * dot(s, &q);
            q.iter_mut().zip(y).for_each(|(qi, yi)| *qi -= a * yi);
            alphas.push((a, rho));
        }
        let gamma = hist.last().map(|(s, y)| dot(s, y) / dot(y, y)).unwrap_or(step0 / g.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30));
        let mut d: Vec<f64> = q.iter().map(|v| v * gamma.abs()).collect();
        for ((s, y), (a, rho)) in hist.iter().zip(alphas.iter().rev()) {
            let bta = rho * dot(y, &d);
            d.iter_mut().zip(s).for_each(|(di, si)| *di += (a - bta) * si);
        }
        project(&mut d);
        if dot(&d, &g) <= 0. {
            hist.clear();
            let n = g.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);
            d = g.iter().map(|v| v * step0 / n).collect();
        }
        // Keep phase steps moderate: at most 1 rad per block per iteration.
        let dmax = d.iter().fold(0f64, |m, v| m.max(v.abs()));
        if dmax > 1. {
            d.iter_mut().for_each(|v| *v /= dmax);
        }
        let mut t = 1.;
        let slope = dot(&d, &g);
        let mut accepted = false;
        for _ in 0..20 {
            let xn: Vec<f64> = x.iter().zip(&d).map(|(a, b)| a + t * b).collect();
            let (fnew, _, _) = pb.eval(&xn, false);
            if fnew >= f + 1e-4 * t * slope {
                let (_, mut gn, _) = pb.eval(&xn, true);
                project(&mut gn);
                let s: Vec<f64> = xn.iter().zip(&x).map(|(a, b)| a - b).collect();
                let y: Vec<f64> = g.iter().zip(&gn).map(|(a, b)| a - b).collect(); // ascent: y = g_old - g_new
                if dot(&s, &y) > 1e-30 {
                    hist.push((s, y));
                    if hist.len() > 10 {
                        hist.remove(0);
                    }
                }
                x = xn;
                f = fnew;
                g = gn;
                accepted = true;
                break;
            }
            t *= 0.5;
        }
        if !accepted {
            println!("line search stalled at iteration {it}");
            break;
        }
        step0 = (step0 * 1.2).min(1.);
        if it % 5 == 0 {
            println!("iteration {it:3}: objective {f:.6}");
        }
    }
    x
}

fn run(root: &Path, world: &mpi::topology::SimpleCommunicator, o: &Options) -> Result<()> {
    let rank0 = world.rank() == 0;
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6;
    let g5 = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&g5, "frames")?;
    ensure!(raw.len() == 24 * 13 * 36);
    let dem_dir = std::env::var_os("LOLA_DEM_DIR").ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required"))?;
    let terrain = Terrain::open(Path::new(&dem_dir))?;
    // Region pixels on the LOLA surface.
    let n_side = (2. * o.half_km / o.step_km).round() as usize;
    let mut points = Vec::new();
    let mut counts = Vec::new();
    for r in &o.regions {
        let (lon, lat) = (r.lon.to_radians(), r.lat.to_radians());
        let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
        let east = [-lon.sin(), lon.cos(), 0.];
        let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
        for j in 0..n_side {
            for i in 0..n_side {
                let x = r.east - o.half_km + (i as f64 + 0.5) * o.step_km;
                let y = r.north - o.half_km + (j as f64 + 0.5) * o.step_km;
                let radius = x.hypot(y);
                let theta = radius / R;
                let scale = if radius > 0. { R * theta.sin() / radius } else { 1. };
                points.push(terrain.point([0, 1, 2].map(|k| R * theta.cos() * up[k] + scale * (x * east[k] + y * north[k]))));
            }
        }
        counts.push(n_side * n_side);
    }
    let np = points.len();
    let nb = (SPAN_S / o.block_s).ceil() as usize;
    if rank0 {
        println!("{} regions, {np} pixels, {nb} blocks of {} s; block sums {:.0} MB per rank", o.regions.len(), o.block_s, (np * nb * 8) as f64 / 1e6);
    }
    // Chebyshev delay per pixel per 10-minute block, each block fitted by one owner rank.
    let mut coef = Vec::with_capacity(24 * 13 * np);
    for (block, aperture) in raw.chunks_exact(13 * 36).enumerate() {
        let frames: Vec<Frame> = aperture.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
        let owner = block as i32 % world.size();
        let mut chunk = vec![0.; 13 * np];
        if world.rank() == owner {
            for (&p, c) in points.iter().zip(chunk.chunks_exact_mut(13)) {
                c.copy_from_slice(&fit(&frames.iter().map(|f| f.delay(p)).collect::<Vec<_>>()));
            }
        }
        world.process_at_rank(owner).broadcast_into(&mut chunk[..]);
        coef.extend(chunk);
    }
    let prior: Option<(Vec<f64>, Vec<f64>)> = match &o.prior {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            Some((read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?))
        }
        None => None,
    };
    let mut g = vec![Complex32::default(); np * nb];
    let sinc = Sinc::new();
    let mut planner = FftPlanner::new();
    let t0 = std::time::Instant::now();
    for shard in (world.rank() as usize..128).step_by(world.size() as usize) {
        let h = hdf5::File::open(root.join(format!("experiment-1652-2100/echoes/rank-{shard:03}.h5")))?;
        let time = read_vec(&h, "utc_s")?;
        let gate = read_vec(&h, "gate_start_s")?;
        let fd = read_vec(&h, "removed_doppler_hz")?;
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1];
        let voltage = ds.read_raw::<f32>()?;
        let nf = (2 * ns).next_power_of_two();
        let fwd = planner.plan_fft_forward(nf);
        let inv = planner.plan_fft_inverse(nf);
        let mut row = vec![C::default(); nf];
        for (i, &utc) in time.iter().enumerate() {
            let t = utc - epoch;
            if !(0. ..SPAN_S).contains(&t) {
                continue;
            }
            row.fill(C::default());
            for (z, s) in row.iter_mut().zip(voltage[i * ns * 2..(i + 1) * ns * 2].chunks_exact(2)) {
                *z = C::new(s[0] as f64, s[1] as f64);
            }
            fwd.process(&mut row);
            for (k, z) in row.iter_mut().enumerate() {
                let f = if k < nf / 2 { k as f64 } else { k as f64 - nf as f64 } * FS / nf as f64;
                *z *= (1. + (f + fd[i]) / FC) / nf as f64;
            }
            inv.process(&mut row);
            let extra = prior.as_ref().map_or(0., |(pt, pv)| interp(pt, pv, utc));
            // Geometry at the time-tag corrected pulse time; block index from the pulse time.
            let tg = (t + o.time_offset).clamp(0., SPAN_S - 1e-6);
            let block = (tg / 600.) as usize;
            let x = (tg.rem_euclid(600.) - 300.) / 300.;
            let b = ((t / o.block_s) as usize).min(nb - 1);
            for p in 0..np {
                let tau = eval(&coef[(block * np + p) * 13..(block * np + p) * 13 + 13], x);
                let delay = tau.rem_euclid(IPP);
                let sample = (delay + o.delay_bias - gate[i]) * FS;
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let phase = std::f64::consts::TAU * (FC * (tau - 2.4) + fd[i] * delay).rem_euclid(1.) + extra;
                let v = sinc.at(&row[..ns], sample) * C::from_polar(1., phase);
                g[p * nb + b] += Complex32::new(v.re as f32, v.im as f32);
            }
        }
    }
    world.barrier();
    if rank0 {
        println!("block sums formed in {:.0} s", t0.elapsed().as_secs_f64());
    }
    let flat = unsafe { std::slice::from_raw_parts(g.as_ptr() as *const f32, g.len() * 2) };
    let root_proc = world.process_at_rank(0);
    if !rank0 {
        root_proc.reduce_into(flat, SystemOperation::sum());
        return Ok(());
    }
    let mut sum = vec![0f32; flat.len()];
    root_proc.reduce_into_root(flat, &mut sum[..], SystemOperation::sum());
    drop(g);
    let all: Vec<Complex32> = sum.chunks_exact(2).map(|z| Complex32::new(z[0], z[1])).collect();
    drop(sum);
    let mut sites = Vec::new();
    let mut offset = 0;
    for &c in &counts {
        sites.push(Site { np: c, g: all[offset * nb..(offset + c) * nb].to_vec() });
        offset += c;
    }
    drop(all);
    let nlooks = ((SPAN_S - LOOK_S) / (0.5 * LOOK_S)) as usize + 1;
    let looks: Vec<Vec<(usize, f64)>> = (0..nlooks)
        .map(|k| (0..nb).filter_map(|b| { let w = hann((b as f64 + 0.5) * o.block_s, k); (w > 0.).then_some((b, w)) }).collect())
        .collect();
    let mut pb = Problem { sites: &sites, nb, looks, lambda: o.lambda, norm: Vec::new() };
    let zero = vec![0.; nb];
    let (_, _, c0) = pb.eval(&zero, false);
    pb.norm = c0.clone();
    let psi = maximise(&pb, o.iterations);
    let (fin, _, c1) = pb.eval(&psi, false);
    println!("objective {:.6} -> {:.6}", (pb.norm.len() * 2) as f64 - 0., fin);
    for (i, (a, b)) in c0.iter().zip(&c1).enumerate() {
        let ml0 = a.1.iter().sum::<f64>() / a.1.len() as f64;
        let ml1 = b.1.iter().sum::<f64>() / b.1.len() as f64;
        println!("region {i}: multilook contrast {:.4} -> {:.4}; mean single-look contrast {:.4} -> {:.4}", a.0, b.0, ml0, ml1);
    }
    let centres: Vec<f64> = (0..nb).map(|b| epoch + (b as f64 + 0.5) * o.block_s).collect();
    let total: Vec<f64> = centres
        .iter()
        .zip(&psi)
        .map(|(&t, &v)| v + prior.as_ref().map_or(0., |(pt, pv)| interp(pt, pv, t)))
        .collect();
    let span = psi.iter().cloned().fold(f64::MIN, f64::max) - psi.iter().cloned().fold(f64::MAX, f64::min);
    println!("estimated increment span {span:.2} rad");
    let f = hdf5::File::create(&o.out)?;
    save_vec(&f, "utc_s", &centres)?;
    save_vec(&f, "phase_rad", &total)?;
    save_vec(&f, "increment_rad", &psi)?;
    save_vec(&f, "region_lon_lat_east_north", &o.regions.iter().flat_map(|r| [r.lon, r.lat, r.east, r.north]).collect::<Vec<_>>())?;
    save_vec(&f, "multilook_contrast_before_after", &c0.iter().zip(&c1).flat_map(|(a, b)| [a.0, b.0]).collect::<Vec<_>>())?;
    text(&f, "method", "Common-phase sharpness autofocus: exact backprojection block sums at LOLA pixel regions; objective is the normalised contrast of the 15-look multilook power plus the mean single-look contrast, each relative to its start, with a second-difference smoothness penalty; constant and linear phase projected out; L-BFGS.")?;
    Ok(())
}

fn options() -> Result<Options> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: autofocus-sharpness ROOT OUT_H5 [options] --region LON LAT E N ...");
    let mut o = Options { out: a[2].clone().into(), prior: None, block_s: 10., lambda: 1e-4, iterations: 60, regions: Vec::new(), half_km: 4., step_km: 0.05, time_offset: 0., delay_bias: 0. };
    let mut i = 3;
    let num = |i: usize| -> Result<f64> { Ok(a.get(i).ok_or_else(|| anyhow::anyhow!("missing value"))?.parse()?) };
    while i < a.len() {
        match a[i].as_str() {
            "--phase" => { o.prior = Some(a.get(i + 1).ok_or_else(|| anyhow::anyhow!("--phase FILE"))?.into()); i += 2; }
            "--block-seconds" => { o.block_s = num(i + 1)?; i += 2; }
            "--lambda" => { o.lambda = num(i + 1)?; i += 2; }
            "--iterations" => { o.iterations = num(i + 1)? as usize; i += 2; }
            "--half-km" => { o.half_km = num(i + 1)?; i += 2; }
            "--time-offset" => { o.time_offset = num(i + 1)?; i += 2; }
            "--delay-bias" => { o.delay_bias = num(i + 1)?; i += 2; }
            "--step-km" => { o.step_km = num(i + 1)?; i += 2; }
            "--points" => {
                let h = hdf5::File::open(a.get(i + 1).ok_or_else(|| anyhow::anyhow!("--points FILE"))?)?;
                let c = read_vec(&h, "centre_lon_lat_deg")?;
                for (e, n) in read_vec(&h, "east_km")?.into_iter().zip(read_vec(&h, "north_km")?) {
                    o.regions.push(Region { lon: c[0], lat: c[1], east: e, north: n });
                }
                i += 2;
            }
            "--region" => {
                o.regions.push(Region { lon: num(i + 1)?, lat: num(i + 2)?, east: num(i + 3)?, north: num(i + 4)? });
                i += 5;
            }
            v => anyhow::bail!("unrecognised argument {v}"),
        }
    }
    ensure!(!o.regions.is_empty(), "at least one --region is required");
    Ok(o)
}

fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let root = std::env::args_os().nth(1).ok_or_else(|| anyhow::anyhow!("missing product root"))?;
    let o = match options() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("{e:#}");
            world.abort(2);
        }
    };
    if let Err(e) = run(Path::new(&root), &world, &o) {
        eprintln!("rank {}: {e:#}", world.rank());
        world.abort(1);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gradient_matches_finite_differences() {
        let (np, nb) = (30, 24);
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let sites: Vec<Site> = (0..2)
            .map(|_| Site { np, g: (0..np * nb).map(|_| Complex32::new(rnd() as f32, rnd() as f32)).collect() })
            .collect();
        let looks: Vec<Vec<(usize, f64)>> = (0..3).map(|k| (k * 6..k * 6 + 12).map(|b| (b, 0.3 + 0.05 * (b % 5) as f64)).collect()).collect();
        let mut pb = Problem { sites: &sites, nb, looks, lambda: 1e-2, norm: Vec::new() };
        let zero = vec![0.; nb];
        pb.norm = pb.eval(&zero, false).2;
        let psi: Vec<f64> = (0..nb).map(|_| rnd()).collect();
        let (_, g, _) = pb.eval(&psi, true);
        for b in [0, 5, 11, 17, 23] {
            let h = 1e-6;
            let mut p1 = psi.clone();
            p1[b] += h;
            let mut p0 = psi.clone();
            p0[b] -= h;
            let fd = (pb.eval(&p1, false).0 - pb.eval(&p0, false).0) / (2. * h);
            assert!((fd - g[b]).abs() < 1e-5 * (1. + fd.abs()), "block {b}: analytic {} finite {fd}", g[b]);
        }
    }
}
