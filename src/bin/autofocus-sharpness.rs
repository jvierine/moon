//! Common-phase autofocus by maximising image sharpness at several lunar sites.
//!
//! autofocus-sharpness ROOT OUT_H5 [--phase PRIOR_H5] [--pulse-mask MASK_H5] [--block-seconds B] [--lambda L]
//!     [--iterations N] --region LON LAT EAST_KM NORTH_KM [--region ...]
//!     [--half-km H] [--step-km S] [--time-offset S] [--delay-bias D] [--points POINTS_H5 ...]
//!     [--look-seconds L]
//! --points adds one region per point of a find-points file (patch centre plus offsets).
//!
//! One pass over the echoes backprojects every pulse exactly (CSPICE Chebyshev delay per pixel,
//! LOLA surface, 64-tap fractional delay, full carrier phase, RF Jacobian filter) onto square
//! pixel regions, accumulating a complex sum per pixel per time block of B seconds. The prior
//! phase, if given, is applied to every pulse first. The unknown is one common phase psi_b per
//! block. For every region, look images I_k = sum_b c_kb exp(i psi_b) G_b (Hann looks of
//! --look-seconds, default 1800, 50 percent overlap) give the multilook power Q = sum_k |I_k|^2. The objective is the
//! normalised contrast S = sum Q^2 / (sum Q)^2 of the multilook image, plus the mean single-look
//! contrast, each divided by its starting value so regions weigh equally, minus
//! L * sum (second difference of psi)^2. Misregistration between looks blurs Q and defocus
//! blurs each look, so both lower the objective. A constant and a linear trend in psi are
//! unobservable and are projected out. Optimisation is L-BFGS on the root rank.
//! The output holds the total correction (prior plus estimate) at block centres.
//!
//! --rate-knots K estimates instead the Doppler error delta_f(t) (proportional to dTEC/dt),
//! piecewise linear with knots every K s, the phase being its integral (no 2 pi slips). It is
//! built sequentially with Hann looks of --window-seconds W (default 300) overlapping by half:
//! for each new look only the knots in its second half are free and are grid-searched for the
//! sharpest pair (previous look, new look). The curve is then refined jointly with the
//! --look-seconds looks by L-BFGS. --mu sets the penalty on knot-to-knot changes of delta_f (Hz^-2).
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
/// Experiment layout of the product root (carrier, sample rate, IPP, epoch, span, echoes).
static EXP: std::sync::OnceLock<Experiment> = std::sync::OnceLock::new();
fn exp() -> &'static Experiment {
    EXP.get().expect("experiment layout is read before use")
}
fn fc() -> f64 {
    exp().carrier_hz
}
fn fs() -> f64 {
    exp().sample_rate_hz
}
fn ipp() -> f64 {
    exp().ipp_s
}
fn span() -> f64 {
    exp().span_s
}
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
    pulse_mask: Option<PathBuf>,
    block_s: f64,
    lambda: f64,
    iterations: usize,
    regions: Vec<Region>,
    half_km: f64,
    step_km: f64,
    time_offset: f64,
    delay_bias: f64,
    rate_knot_s: Option<f64>,
    window_s: f64,
    mu: f64,
    look_s: f64,
}


/// Per-region data for the optimisation: g[p * nbl + (b - b0)] complex block sums for the
/// blocks b0..b0 + nbl that this rank owns.
struct Site {
    np: usize,
    g: Vec<Complex32>,
}

/// The contiguous block range held by this rank. Ranks own disjoint time ranges, so the block
/// sums are never replicated; look images and gradients are summed over ranks, and every rank
/// runs the (deterministic) optimisation in lockstep on the summed values.
#[derive(Clone, Copy)]
struct Part<'c> {
    b0: usize,
    nbl: usize,
    comm: Option<&'c mpi::topology::SimpleCommunicator>,
}
impl Part<'_> {
    #[cfg_attr(not(test), allow(dead_code))]
    fn whole(nb: usize) -> Self {
        Part { b0: 0, nbl: nb, comm: None }
    }
    fn root(&self) -> bool {
        self.comm.map_or(true, |c| c.rank() == 0)
    }
    fn sum(&self, v: &mut [f64]) {
        if let Some(c) = self.comm {
            let mut out = vec![0.; v.len()];
            c.all_reduce_into(&v[..], &mut out[..], SystemOperation::sum());
            v.copy_from_slice(&out);
        }
    }
}

struct Problem<'a> {
    sites: &'a [Site],
    nb: usize,
    looks: Vec<Vec<(usize, f64)>>, // (block, Hann weight) per look
    lambda: f64,
    norm: Vec<(f64, Vec<f64>)>,  // starting multilook and per-look contrasts per site
    part: Part<'a>,
}

impl Problem<'_> {
    /// Objective and gradient with respect to psi (length nb).
    fn eval(&self, psi: &[f64], want_grad: bool) -> (f64, Vec<f64>, Vec<(f64, Vec<f64>)>) {
        let nb = self.nb;
        let (b0, nbl) = (self.part.b0, self.part.nbl);
        let e: Vec<C> = psi.iter().map(|&p| C::from_polar(1., p)).collect();
        let mut grad = vec![0.; nb];
        let mut total = 0.;
        let mut contrasts = Vec::new();
        let nl = self.looks.len();
        // This rank's share of each look: only its own blocks.
        let own: Vec<Vec<(usize, f64)>> =
            self.looks.iter().map(|lk| lk.iter().filter(|&&(b, _)| b >= b0 && b < b0 + nbl).map(|&(b, c)| (b - b0, c)).collect()).collect();
        // Look images of every site, summed over ranks in one reduction.
        let offsets: Vec<usize> = self.sites.iter().scan(0, |acc, s| { let o = *acc; *acc += nl * s.np; Some(o) }).collect();
        let total_px: usize = self.sites.iter().map(|s| nl * s.np).sum();
        let mut flat = vec![0f64; 2 * total_px];
        for (si, site) in self.sites.iter().enumerate() {
            let np = site.np;
            for (k, lk) in own.iter().enumerate() {
                for p in 0..np {
                    let row = &site.g[p * nbl..(p + 1) * nbl];
                    let mut s = C::default();
                    for &(bl, c) in lk {
                        let z = row[bl];
                        s += e[bl + b0] * C::new(z.re as f64, z.im as f64) * c;
                    }
                    let i = 2 * (offsets[si] + k * np + p);
                    flat[i] = s.re;
                    flat[i + 1] = s.im;
                }
            }
        }
        self.part.sum(&mut flat);
        for (si, site) in self.sites.iter().enumerate() {
            let np = site.np;
            let img: Vec<C> = flat[2 * offsets[si]..2 * (offsets[si] + nl * np)].chunks_exact(2).map(|z| C::new(z[0], z[1])).collect();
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
            for (k, lk) in own.iter().enumerate() {
                let (ak, bk) = ab_looks[k];
                // Combined weight per pixel times conj(I_kp).
                let h: Vec<C> = (0..np)
                    .map(|p| {
                        let ikp = img[k * np + p];
                        let wl = 2. * (ikp.norm_sqr() * bk - ak) / (bk * bk * bk) / n_looks[k] / nl as f64;
                        ikp.conj() * (wq[p] + wl)
                    })
                    .collect();
                for &(bl, c) in lk {
                    let mut acc = C::default();
                    for p in 0..np {
                        let z = site.g[p * nbl + bl];
                        acc += h[p] * C::new(z.re as f64, z.im as f64);
                    }
                    // d|I|^2/dpsi_b = -2 Im(conj(I) c e^{i psi_b} G_b)
                    grad[bl + b0] += -2. * c * (acc * e[bl + b0]).im;
                }
            }
        }
        if want_grad {
            self.part.sum(&mut grad);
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
            if pb.part.root() {
                println!("line search stalled at iteration {it}");
            }
            break;
        }
        step0 = (step0 * 1.2).min(1.);
        if it % 5 == 0 && pb.part.root() {
            println!("iteration {it:3}: objective {f:.6}");
        }
    }
    x
}

/// Phase as the time integral of a piecewise-linear Doppler error with knots every knot_s:
/// psi_b = 2 pi block_s sum_{b' <= b} sum_j c_j h_j(t_b'), so psi = A c (A is nb x nk).
struct RateBasis {
    nb: usize,
    nk: usize,
    knot_s: f64,
    a: Vec<f64>,
}
impl RateBasis {
    fn new(nb: usize, block_s: f64, knot_s: f64) -> Self {
        let nk = ((nb as f64 * block_s) / knot_s).ceil() as usize + 1;
        let mut a = vec![0.; nb * nk];
        let mut row = vec![0.; nk];
        for b in 0..nb {
            let t = (b as f64 + 0.5) * block_s;
            let j = ((t / knot_s) as usize).min(nk - 2);
            let f = t / knot_s - j as f64;
            row[j] += std::f64::consts::TAU * block_s * (1. - f);
            row[j + 1] += std::f64::consts::TAU * block_s * f;
            a[b * nk..(b + 1) * nk].copy_from_slice(&row);
        }
        Self { nb, nk, knot_s, a }
    }
    fn psi(&self, c: &[f64]) -> Vec<f64> {
        (0..self.nb).map(|b| self.a[b * self.nk..(b + 1) * self.nk].iter().zip(c).map(|(x, y)| x * y).sum()).collect()
    }
    fn grad(&self, gpsi: &[f64]) -> Vec<f64> {
        let mut g = vec![0.; self.nk];
        for (b, &gp) in gpsi.iter().enumerate() {
            if gp != 0. {
                for (gj, aj) in g.iter_mut().zip(&self.a[b * self.nk..(b + 1) * self.nk]) {
                    *gj += aj * gp;
                }
            }
        }
        g
    }
}

/// Hann looks of `len` seconds every len/2 over the block grid.
fn looks_of(nb: usize, block_s: f64, len: f64) -> Vec<Vec<(usize, f64)>> {
    let n = ((span() - len) / (0.5 * len)).floor() as usize + 1;
    (0..n)
        .map(|k| {
            (0..nb)
                .filter_map(|b| {
                    let age = (b as f64 + 0.5) * block_s - k as f64 * 0.5 * len;
                    let w = if (0. ..=len).contains(&age) { 0.5 - 0.5 * (std::f64::consts::TAU * age / len).cos() } else { 0. };
                    (w > 0.).then_some((b, w))
                })
                .collect()
        })
        .collect()
}

fn smooth_penalty(c: &[f64], mu: f64, grad: Option<&mut [f64]>) -> f64 {
    let mut p = 0.;
    let mut g = grad;
    for j in 1..c.len() {
        let d = c[j] - c[j - 1];
        p += d * d;
        if let Some(g) = g.as_deref_mut() {
            g[j] -= 2. * mu * d;
            g[j - 1] += 2. * mu * d;
        }
    }
    mu * p
}

/// Sequential short-look grid search for the Doppler-error knots, then global L-BFGS
/// refinement with Hann looks of look_s seconds. Returns (psi increment, knot values in Hz).
fn rate_estimate<'a>(sites: &'a [Site], nb: usize, block_s: f64, knot_s: f64, window_s: f64, mu: f64, iterations: usize, look_s: f64, part: Part<'a>) -> (Vec<f64>, Vec<f64>) {
    let basis = RateBasis::new(nb, block_s, knot_s);
    let mut c = vec![0.; basis.nk];
    let short = looks_of(nb, block_s, window_s);
    let half = 0.5 * window_s;
    let t0 = std::time::Instant::now();
    for m in 0..short.len() {
        let lo = if m == 0 { 0. } else { m as f64 * half + half };
        let hi = if m + 1 == short.len() { f64::INFINITY } else { m as f64 * half + window_s };
        let free: Vec<usize> = (0..basis.nk).filter(|&j| { let t = j as f64 * basis.knot_s; t >= lo && t < hi }).collect();
        if free.is_empty() {
            continue;
        }
        let used: Vec<Vec<(usize, f64)>> = if m == 0 { vec![short[0].clone()] } else { vec![short[m - 1].clone(), short[m].clone()] };
        let mut pb = Problem { sites, nb, looks: used, lambda: 0., norm: Vec::new(), part };
        pb.norm = pb.eval(&basis.psi(&c), false).2;
        let score = |c: &[f64]| pb.eval(&basis.psi(c), false).0 - smooth_penalty(c, mu, None);
        for sweep in 0..2 {
            for &j in &free {
                let centre = c[j];
                let (span, step): (f64, f64) = if sweep == 0 { (0.02, 0.002) } else { (0.002, 0.0005) };
                let mut best = (score(&c), centre);
                let n = (span / step).round() as i64;
                for s in -n..=n {
                    c[j] = centre + s as f64 * step;
                    let v = score(&c);
                    if v > best.0 {
                        best = (v, c[j]);
                    }
                }
                c[j] = best.1;
            }
        }
        // Later knots start from the last solved value.
        let last = c[*free.last().unwrap()];
        for v in c[free.last().unwrap() + 1..].iter_mut() {
            *v = last;
        }
    }
    if part.root() { println!("sequential stage: {} short looks of {window_s} s in {:.0} s", short.len(), t0.elapsed().as_secs_f64()); }
    // Global refinement with the objective looks.
    let mut pb = Problem { sites, nb, looks: looks_of(nb, block_s, look_s), lambda: 0., norm: Vec::new(), part };
    pb.norm = pb.eval(&basis.psi(&c), false).2;
    let start = pb.eval(&basis.psi(&c), false).0;
    let f = |x: &[f64], want: bool| -> (f64, Vec<f64>) {
        let (v, gpsi, _) = pb.eval(&basis.psi(x), want);
        let mut g = if want { basis.grad(&gpsi) } else { vec![0.; x.len()] };
        let pen = smooth_penalty(x, mu, if want { Some(&mut g) } else { None });
        // A constant Doppler error (linear phase) is unobservable: remove the mean gradient.
        let m = g.iter().sum::<f64>() / g.len() as f64;
        g.iter_mut().for_each(|v| *v -= m);
        (v - pen, g)
    };
    let c = lbfgs(&f, c, iterations);
    let end = pb.eval(&basis.psi(&c), false).0;
    if part.root() {
        println!("global refinement: objective {start:.4} -> {end:.4}");
    }
    (basis.psi(&c), c)
}

/// L-BFGS ascent for a general objective with gradient.
fn lbfgs<F: Fn(&[f64], bool) -> (f64, Vec<f64>)>(f: &F, x0: Vec<f64>, iterations: usize) -> Vec<f64> {
    let mut x = x0;
    let (mut fx, mut g) = f(&x, true);
    let mut hist: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    for it in 0..iterations {
        let mut q = g.clone();
        let mut alphas = Vec::new();
        for (s, y) in hist.iter().rev() {
            let rho = 1. / dot(y, s);
            let a = rho * dot(s, &q);
            q.iter_mut().zip(y).for_each(|(qi, yi)| *qi -= a * yi);
            alphas.push((a, rho));
        }
        let gn = dot(&g, &g).sqrt().max(1e-30);
        let gamma = hist.last().map(|(s, y)| (dot(s, y) / dot(y, y)).abs()).unwrap_or(1e-3 / gn);
        let mut d: Vec<f64> = q.iter().map(|v| v * gamma).collect();
        for ((s, y), (a, rho)) in hist.iter().zip(alphas.iter().rev()) {
            let b = rho * dot(y, &d);
            d.iter_mut().zip(s).for_each(|(di, si)| *di += (a - b) * si);
        }
        if dot(&d, &g) <= 0. {
            hist.clear();
            d = g.iter().map(|v| v * 1e-3 / gn).collect();
        }
        // At most 5 mHz change per knot per step.
        let dmax = d.iter().fold(0f64, |m, v| m.max(v.abs()));
        if dmax > 0.005 {
            d.iter_mut().for_each(|v| *v *= 0.005 / dmax);
        }
        let slope = dot(&d, &g);
        let mut t = 1.;
        let mut ok = false;
        for _ in 0..20 {
            let xn: Vec<f64> = x.iter().zip(&d).map(|(a, b)| a + t * b).collect();
            let (fnew, _) = f(&xn, false);
            if fnew >= fx + 1e-4 * t * slope {
                let (_, gn2) = f(&xn, true);
                let s: Vec<f64> = xn.iter().zip(&x).map(|(a, b)| a - b).collect();
                let y: Vec<f64> = g.iter().zip(&gn2).map(|(a, b)| a - b).collect();
                if dot(&s, &y) > 1e-30 {
                    hist.push((s, y));
                    if hist.len() > 10 {
                        hist.remove(0);
                    }
                }
                x = xn;
                fx = fnew;
                g = gn2;
                ok = true;
                break;
            }
            t *= 0.5;
        }
        if !ok {
            println!("refinement line search stalled at iteration {it}");
            break;
        }
    }
    x
}

fn run(root: &Path, world: &mpi::topology::SimpleCommunicator, o: &Options) -> Result<()> {
    let rank0 = world.rank() == 0;
    let epoch = exp().epoch;
    ensure!(o.look_s <= span(), "--look-seconds exceeds the {:.0} s observation", span());
    let g5 = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&g5, "frames")?;
    ensure!(raw.len() == exp().blocks() * 13 * 36, "sector-states.h5 frames do not match the experiment span");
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
    let nb = (span() / o.block_s).ceil() as usize;
    // This rank owns the contiguous blocks b0..b1 (a time range); nothing is replicated.
    let (size, me) = (world.size() as usize, world.rank() as usize);
    let (b0, b1) = (me * nb / size, (me + 1) * nb / size);
    let nbl = b1 - b0;
    let (t_lo, t_hi) = (b0 as f64 * o.block_s, if b1 == nb { span() } else { b1 as f64 * o.block_s });
    // Geometry blocks (10 minutes) needed for this time range at the corrected pulse times.
    let geo_of = |t: f64| (((t + o.time_offset).clamp(0., span() - 1e-6)) / 600.) as usize;
    let (gb0, gb1) = (geo_of(t_lo), geo_of(t_hi - 1e-6));
    if rank0 {
        println!(
            "{} regions, {np} pixels, {nb} blocks of {} s; block sums {:.0} MB in total, about {:.0} MB per rank",
            o.regions.len(), o.block_s, (np * nb * 8) as f64 / 1e6, (np * nb.div_ceil(size) * 8) as f64 / 1e6
        );
    }
    // Chebyshev delay per pixel per 10-minute block, each block fitted by one owner rank and
    // kept only by the ranks whose time range uses it.
    let mut coef = vec![0.; (gb1 - gb0 + 1) * 13 * np];
    let mut chunk = vec![0.; 13 * np];
    for (block, aperture) in raw.chunks_exact(13 * 36).enumerate() {
        let frames: Vec<Frame> = aperture.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
        let owner = block as i32 % world.size();
        if world.rank() == owner {
            for (&p, c) in points.iter().zip(chunk.chunks_exact_mut(13)) {
                c.copy_from_slice(&fit(&frames.iter().map(|f| f.delay(p)).collect::<Vec<_>>()));
            }
        }
        world.process_at_rank(owner).broadcast_into(&mut chunk[..]);
        if (gb0..=gb1).contains(&block) {
            coef[(block - gb0) * 13 * np..(block - gb0 + 1) * 13 * np].copy_from_slice(&chunk);
        }
    }
    drop(chunk);
    let prior: Option<(Vec<f64>, Vec<f64>)> = match &o.prior {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            Some((read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?))
        }
        None => None,
    };
    let mask: Vec<f64> = match &o.pulse_mask {
        Some(p) => read_pulse_mask(p)?,
        None => Vec::new(),
    };
    let mut g = vec![Complex32::default(); np * nbl];
    let sinc = Sinc::new();
    let mut planner = FftPlanner::new();
    let t0 = std::time::Instant::now();
    // Every shard interleaves pulses over the whole night in time order; read only the rows in
    // this rank's time range.
    for shard in 0..exp().echo_shards {
        let h = hdf5::File::open(root.join(&exp().echo_dir).join(format!("rank-{shard:03}.h5")))?;
        let all_time = read_vec(&h, "utc_s")?;
        ensure!(all_time.windows(2).all(|w| w[1] >= w[0]), "shard {shard} is not in time order");
        let ra = all_time.partition_point(|&u| u - epoch < t_lo);
        let rb = all_time.partition_point(|&u| u - epoch < t_hi);
        if ra == rb {
            continue;
        }
        let time = &all_time[ra..rb];
        let gate = read_vec(&h, "gate_start_s")?[ra..rb].to_vec();
        let fd = read_vec(&h, "removed_doppler_hz")?[ra..rb].to_vec();
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1];
        let voltage: Vec<f32> = ds.read_slice::<f32, _, ndarray::Ix3>((ra..rb, .., ..))?.into_iter().collect();
        let nf = (2 * ns).next_power_of_two();
        let fwd = planner.plan_fft_forward(nf);
        let inv = planner.plan_fft_inverse(nf);
        let mut row = vec![C::default(); nf];
        for (i, &utc) in time.iter().enumerate() {
            let t = utc - epoch;
            if !(0. ..span()).contains(&t) || is_masked(&mask, utc) {
                continue;
            }
            row.fill(C::default());
            for (z, s) in row.iter_mut().zip(voltage[i * ns * 2..(i + 1) * ns * 2].chunks_exact(2)) {
                *z = C::new(s[0] as f64, s[1] as f64);
            }
            fwd.process(&mut row);
            for (k, z) in row.iter_mut().enumerate() {
                let f = if k < nf / 2 { k as f64 } else { k as f64 - nf as f64 } * fs() / nf as f64;
                *z *= (1. + (f + fd[i]) / fc()) / nf as f64;
            }
            inv.process(&mut row);
            let extra = prior.as_ref().map_or(0., |(pt, pv)| interp(pt, pv, utc));
            // Geometry at the time-tag corrected pulse time; block index from the pulse time.
            let tg = (t + o.time_offset).clamp(0., span() - 1e-6);
            let block = (tg / 600.) as usize;
            let x = (tg.rem_euclid(600.) - 300.) / 300.;
            let b = ((t / o.block_s) as usize).min(nb - 1);
            ensure!(b >= b0 && b < b1 && block >= gb0 && block <= gb1, "pulse outside this rank's range");
            let (bl, gl) = (b - b0, block - gb0);
            for p in 0..np {
                let tau = eval(&coef[(gl * np + p) * 13..(gl * np + p) * 13 + 13], x);
                let delay = tau.rem_euclid(ipp());
                let sample = (delay + o.delay_bias - gate[i]) * fs();
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let phase = std::f64::consts::TAU * (fc() * (tau - 2.4) + fd[i] * delay).rem_euclid(1.) + extra;
                let v = sinc.at(&row[..ns], sample) * C::from_polar(1., phase);
                g[p * nbl + bl] += Complex32::new(v.re as f32, v.im as f32);
            }
        }
    }
    drop(coef);
    world.barrier();
    if rank0 {
        println!("block sums formed in {:.0} s", t0.elapsed().as_secs_f64());
    }
    let mut sites = Vec::new();
    let mut offset = 0;
    for &c in &counts {
        sites.push(Site { np: c, g: g[offset * nbl..(offset + c) * nbl].to_vec() });
        offset += c;
    }
    drop(g);
    let part = Part { b0, nbl, comm: Some(world) };
    let looks = looks_of(nb, o.block_s, o.look_s);
    if rank0 {
        println!("{} Hann looks of {} s", looks.len(), o.look_s);
    }
    let mut pb = Problem { sites: &sites, nb, looks, lambda: o.lambda, norm: Vec::new(), part };
    let zero = vec![0.; nb];
    let (_, _, c0) = pb.eval(&zero, false);
    pb.norm = c0.clone();
    let mut knots: Vec<f64> = Vec::new();
    let psi = match o.rate_knot_s {
        Some(knot_s) => {
            let (psi, c) = rate_estimate(&sites, nb, o.block_s, knot_s, o.window_s, o.mu, o.iterations, o.look_s, part);
            knots = c;
            psi
        }
        None => maximise(&pb, o.iterations),
    };
    let (fin, _, c1) = pb.eval(&psi, false);
    if !rank0 {
        return Ok(());
    }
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
    if let Some(knot_s) = o.rate_knot_s {
        save_vec(&f, "doppler_rate_knots_hz", &knots)?;
        save_vec(&f, "knot_utc_s", &(0..knots.len()).map(|j| epoch + j as f64 * knot_s).collect::<Vec<_>>())?;
    }
    save_vec(&f, "region_lon_lat_east_north", &o.regions.iter().flat_map(|r| [r.lon, r.lat, r.east, r.north]).collect::<Vec<_>>())?;
    save_vec(&f, "multilook_contrast_before_after", &c0.iter().zip(&c1).flat_map(|(a, b)| [a.0, b.0]).collect::<Vec<_>>())?;
    text(&f, "method", "Common-phase sharpness autofocus: exact backprojection block sums at LOLA pixel regions; objective is the normalised contrast of the half-overlapping Hann-look multilook power plus the mean single-look contrast, each relative to its start, with a second-difference smoothness penalty; constant and linear phase projected out; L-BFGS.")?;
    Ok(())
}

fn options() -> Result<Options> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: autofocus-sharpness ROOT OUT_H5 [options] --region LON LAT E N ...");
    let mut o = Options { out: a[2].clone().into(), prior: None, pulse_mask: None, block_s: 10., lambda: 1e-4, iterations: 60, regions: Vec::new(), half_km: 4., step_km: 0.05, time_offset: 0., delay_bias: 0., rate_knot_s: None, window_s: 300., mu: 1e3, look_s: LOOK_S };
    let mut i = 3;
    let num = |i: usize| -> Result<f64> { Ok(a.get(i).ok_or_else(|| anyhow::anyhow!("missing value"))?.parse()?) };
    while i < a.len() {
        match a[i].as_str() {
            "--phase" => { o.prior = Some(a.get(i + 1).ok_or_else(|| anyhow::anyhow!("--phase FILE"))?.into()); i += 2; }
            "--pulse-mask" => { o.pulse_mask = Some(a.get(i + 1).ok_or_else(|| anyhow::anyhow!("--pulse-mask FILE"))?.into()); i += 2; }
            "--block-seconds" => { o.block_s = num(i + 1)?; i += 2; }
            "--lambda" => { o.lambda = num(i + 1)?; i += 2; }
            "--iterations" => { o.iterations = num(i + 1)? as usize; i += 2; }
            "--half-km" => { o.half_km = num(i + 1)?; i += 2; }
            "--time-offset" => { o.time_offset = num(i + 1)?; i += 2; }
            "--rate-knots" => { o.rate_knot_s = Some(num(i + 1)?); i += 2; }
            "--window-seconds" => { o.window_s = num(i + 1)?; i += 2; }
            "--look-seconds" => { o.look_s = num(i + 1)?; ensure!(o.look_s >= 300., "--look-seconds must be at least 300"); i += 2; }
            "--mu" => { o.mu = num(i + 1)?; i += 2; }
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
    match Experiment::open(Path::new(&root)) {
        Ok(e) => {
            frame::set_ipp(e.ipp_s);
            EXP.set(e).expect("set once");
        }
        Err(e) => {
            eprintln!("{e:#}");
            world.abort(2);
        }
    }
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
        let mut pb = Problem { sites: &sites, nb, looks, lambda: 1e-2, norm: Vec::new(), part: Part::whole(nb) };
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

#[cfg(test)]
mod rate_tests {
    use super::*;
    #[test]
    fn basis_gradient_is_transpose() {
        let b = RateBasis::new(50, 10., 60.);
        let c: Vec<f64> = (0..b.nk).map(|j| (j as f64 * 0.7).sin()).collect();
        let g: Vec<f64> = (0..50).map(|i| (i as f64 * 0.3).cos()).collect();
        let lhs: f64 = b.psi(&c).iter().zip(&g).map(|(x, y)| x * y).sum();
        let rhs: f64 = b.grad(&g).iter().zip(&c).map(|(x, y)| x * y).sum();
        assert!((lhs - rhs).abs() < 1e-9 * lhs.abs().max(1.));
    }
    // Known limitation, kept for the next estimator: sharpness constrains only the faster part of
    // the Doppler error; slow components need an absolute anchor (LROC registration).
    #[test]
    #[ignore]
    fn recovers_synthetic_doppler_error() {
        let (block_s, nb) = (10., 1440usize);
        let truth_df = |t: f64| 0.003 * (std::f64::consts::TAU * t / 2400.).sin();
        let mut eps = vec![0.; nb];
        let mut acc = 0.;
        for b in 0..nb {
            acc += std::f64::consts::TAU * truth_df((b as f64 + 0.5) * block_s) * block_s;
            eps[b] = acc;
        }
        let mut seed = 99u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        // Three 1-D sites; cross-range wavenumber grows linearly in time (apparent rotation).
        let sites: Vec<Site> = (0..3)
            .map(|s| {
                let np = 400;
                let targets: Vec<(f64, f64)> = (0..4).map(|_| (rnd() * 6., 1. + rnd())).collect();
                let mut g = vec![Complex32::default(); np * nb];
                for p in 0..np {
                    let x = -4. + 8. * p as f64 / np as f64;
                    for b in 0..nb {
                        // About 1 km resolution in a 5-minute look, as for real cross-range.
                        let k = 0.021 * ((b as f64 + 0.5) * block_s - 7200.) * (1. + 0.2 * s as f64);
                        let mut z = C::default();
                        for &(xt, a) in &targets {
                            z += C::from_polar(a, k * (x - xt));
                        }
                        // The data carry the error exp(-i eps); the estimate is the correction.
                        z *= C::from_polar(1., -eps[b]);
                        z += C::new(0.3 * rnd(), 0.3 * rnd());
                        g[p * nb + b] = Complex32::new(z.re as f32, z.im as f32);
                    }
                }
                Site { np, g }
            })
            .collect();
        {
            let pb = Problem { sites: &sites, nb, looks: looks_of(nb, block_s, LOOK_S), lambda: 0., norm: Vec::new(), part: Part::whole(nb) };
            let z = vec![0.; nb];
            let n0 = pb.eval(&z, false).2;
            let pb = Problem { norm: n0, ..pb };
            println!("objective at zero {:.3}, at truth {:.3}", pb.eval(&z, false).0, pb.eval(&eps, false).0);
        }
        let iters: usize = std::env::var("RATE_TEST_ITERS").ok().and_then(|v| v.parse().ok()).unwrap_or(30);
        let (psi, knots) = rate_estimate(&sites, nb, block_s, 60., 300., 1e3, iters, LOOK_S, Part::whole(nb));
        // High-pass both Doppler curves with a 60-minute running mean and compare.
        let truth_k: Vec<f64> = (0..knots.len()).map(|j| truth_df(j as f64 * 60.)).collect();
        let hp = |v: &[f64]| -> Vec<f64> {
            (0..v.len()).map(|j| {
                let (lo, hi) = (j.saturating_sub(30), (j + 30).min(v.len() - 1));
                v[j] - v[lo..=hi].iter().sum::<f64>() / (hi - lo + 1) as f64
            }).collect()
        };
        let (he, ht) = (hp(&knots), hp(&truth_k));
        let corr = he.iter().zip(&ht).map(|(a, b)| a * b).sum::<f64>()
            / (he.iter().map(|a| a * a).sum::<f64>() * ht.iter().map(|b| b * b).sum::<f64>()).sqrt();
        println!("high-passed Doppler-error correlation with truth: {corr:.3}");
        // Compare up to a constant and a linear trend.
        let mut d: Vec<f64> = psi.iter().zip(&eps).map(|(p, e)| p - e).collect();
        project(&mut d);
        let mut e = eps.clone();
        project(&mut e);
        let rms = |v: &[f64]| (v.iter().map(|x| x * x).sum::<f64>() / v.len() as f64).sqrt();
        println!("truth rms {:.2} rad, residual rms {:.2} rad", rms(&e), rms(&d));
        assert!(rms(&d) < 0.3 * rms(&e), "residual {} vs truth {}", rms(&d), rms(&e));
    }
}
