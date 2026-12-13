//! Patch imaging by centre-referenced motion compensation and a 2-D non-uniform FFT.
//!
//! fft-patch-looks ROOT --centre LON_DEG LAT_DEG [--law SCATTERING_LAW_H5] [--out DIR]
//!     [--name NAME] [--sub N] [--simulate EAST_KM NORTH_KM] [--phase CORRECTION_H5] [--pulse-mask MASK_H5]
//!     [--look-seconds L] [--window START END] [--cell-km C] [--cells N] [--time-offset S] [--centres CENTRES_H5]
//! --centres images every listed centre (lon_deg, lat_deg, index) in one pass over the echoes,
//! writing patch-NNNNN.h5 for each and skipping those already present.
//! --echo-dataset NAME reads that dataset of each shard (default complex_echo; e.g. oc_echo).
//! --complex also writes the complex field of every look at the fine surface samples (look_field_re_im).
//! Shards with gate_delay_s hold absolute two-way gate delays (remote receivers, no IPP wrap).
//! --time-offset evaluates the reference geometry at pulse time + S seconds (time-tag bias).
//! --delay-bias D adds D seconds of instrumental group delay to the echo position only.
//! --chips FILE (east_km, north_km) saves native-resolution power chips of half-width
//! --chip-half-km (default 2) around each listed point, for every look.
//! --cell-km sets the output cell (default 0.5 km) and --cells the cells per side (default 240),
//! so the patch is cells x C wide.
//!
//! Looks are Hann windows of L seconds (default 1800) starting every L/2 seconds.
//! --window START END (seconds after the experiment epoch) restricts processing to that interval:
//! pulses outside it are skipped and the first look starts at START.
//!
//! --phase adds a common per-pulse phase psi(utc) (datasets utc_s, phase_rad) after motion
//! compensation, e.g. an estimated ionospheric or clock phase.
//! --pulse-mask skips the pulses listed in masked_utc_s of a pulse-mask product (interference).
//!
//! --simulate replaces the recorded echoes with a unit point scatterer on the LOLA surface at
//! the given patch offset, synthesised with its own exact nonlinear delay and carrier phase
//! (not the linearised model) at 2 Hz pulse spacing, and also writes the fine power and the
//! complex focused field around it.
//!
//! Every pulse is shifted and phase-rotated so that the exact nonlinear two-way delay and
//! carrier phase of the patch centre (LOLA surface point) are removed. The residual delay of a
//! surface point at offset dp from the centre is then linearised, dtau = g(t).dp, with g the
//! centre's delay gradient. Each fast-time frequency sample of a pulse is a sample of the
//! surface reflectivity spectrum at wavenumber k = 2 pi (fc + fd + f) g(t). Height is folded
//! into the imaging plane per look (g_up ~ a g_east + b g_north), the samples are gridded with
//! a Kaiser-Bessel NUFFT, and the image is read out at LOLA surface points on a fine grid whose
//! power is averaged into 0.5 km cells. Weights, phase conventions, the RF Jacobian and the
//! scattering normalization follow focus-patch-looks; the normalization uses the centre's
//! incidence per pulse and a per-pixel incidence ratio at each look's mid-time.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    terrain::Terrain,
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;
use std::path::{Path, PathBuf};

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
#[path = "patch_support/nufft.rs"]
mod nufft;
#[path = "patch_support/scatter.rs"]
#[allow(dead_code)]
mod scatter;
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
const CELLS: usize = 240; // default cells per side
const STEP_KM: f64 = 1.0; // finite-difference step for the delay gradient

type V = [f64; 3];
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn add(a: V, b: V, s: f64) -> V {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

struct Options {
    centre: (f64, f64),
    law: Option<PathBuf>,
    out: Option<PathBuf>,
    name: Option<String>,
    sub: usize,
    simulate: Option<(f64, f64)>,
    phase: Option<PathBuf>,
    pulse_mask: Option<PathBuf>,
    look_s: f64,
    window: Option<(f64, f64)>,
    cell_km: f64,
    time_offset: f64,
    delay_bias: f64,
    chips: Option<PathBuf>,
    chip_half_km: f64,
    centres: Option<PathBuf>,
    patch_batch: Option<usize>,
    cells: usize,
    echo_dataset: String,
    complex: bool,
}

/// Chebyshev blocks of the centre delay, its east/north/up gradient (s/km) and incidence.
struct Geometry {
    coef: Vec<[Vec<f64>; 5]>,
}
impl Geometry {
    fn at(&self, t: f64) -> (f64, V, f64) {
        let block = ((t / 600.) as usize).min(self.coef.len() - 1);
        let x = ((t - 600. * block as f64 - 300.) / 300.).clamp(-1., 1.);
        let c = &self.coef[block];
        (eval(&c[0], x), [eval(&c[1], x), eval(&c[2], x), eval(&c[3], x)], eval(&c[4], x))
    }
}

/// Per-look imaging plane: height fold, rotation, wavenumber offset and grid.
#[derive(Clone, Copy, Default)]
struct Look {
    a: f64,
    b: f64,
    xh: [f64; 2],
    yh: [f64; 2],
    k0: f64,
    dx: f64,
    dy: f64,
    xc: f64,
    yc: f64,
    nx: usize,
    ny: usize,
    fold_phase_rms: f64,
    doppler_rate: f64,
    delay_per_km: f64,
}
impl Look {
    fn plane(&self, d: V) -> (f64, f64) {
        let (e, n) = (d[0] + self.a * d[2], d[1] + self.b * d[2]);
        (e * self.xh[0] + n * self.xh[1], e * self.yh[0] + n * self.yh[1])
    }
}

/// Processed interval (seconds after the epoch): --window, default the whole observation.
static WINDOW: std::sync::OnceLock<(f64, f64)> = std::sync::OnceLock::new();
fn window() -> (f64, f64) {
    *WINDOW.get_or_init(|| (0., span()))
}

/// Start of look `k` (seconds after the epoch): looks of `len` seconds every len/2 from the window start.
fn look_start(k: usize, len: f64) -> f64 {
    window().0 + 0.5 * len * k as f64
}

/// Number of whole looks of `len` seconds inside the window.
fn look_count(len: f64) -> usize {
    let (a, b) = window();
    ((b - a - len) / (0.5 * len)).floor() as usize + 1
}

/// Hann weight of look `look` for looks of length `len` seconds starting every len/2.
fn hann(t: f64, look: usize, len: f64) -> f64 {
    let age = t - look_start(look, len);
    if (0. ..=len).contains(&age) {
        0.5 - 0.5 * (std::f64::consts::TAU * age / len).cos()
    } else {
        0.
    }
}

/// Twofold band-limited upsampling of an nx x ny complex image by zero padding its spectrum.
fn upsample(img: &[C], nx: usize, ny: usize) -> Vec<C> {
    let (mx, my) = (2 * nx, 2 * ny);
    let mut planner = FftPlanner::<f64>::new();
    let mut g = img.to_vec();
    let fx = planner.plan_fft_forward(nx);
    for row in g.chunks_exact_mut(nx) {
        fx.process(row);
    }
    let fy = planner.plan_fft_forward(ny);
    let mut col = vec![C::default(); ny];
    for x in 0..nx {
        for y in 0..ny {
            col[y] = g[y * nx + x];
        }
        fy.process(&mut col);
        for y in 0..ny {
            g[y * nx + x] = col[y];
        }
    }
    let mut big = vec![C::default(); mx * my];
    let fold = |i: usize, n: usize, m: usize| if i < n / 2 { i } else { i + m - n };
    for y in 0..ny {
        for x in 0..nx {
            big[fold(y, ny, my) * mx + fold(x, nx, mx)] = g[y * nx + x] / (nx * ny) as f64;
        }
    }
    let ix = planner.plan_fft_inverse(mx);
    for row in big.chunks_exact_mut(mx) {
        ix.process(row);
    }
    let iy = planner.plan_fft_inverse(my);
    let mut col = vec![C::default(); my];
    for x in 0..mx {
        for y in 0..my {
            col[y] = big[y * mx + x];
        }
        iy.process(&mut col);
        for y in 0..my {
            big[y * mx + x] = col[y];
        }
    }
    big
}

/// Everything one patch needs during and after the shared pass over the echoes.
struct Patch {
    name: String,
    lon: f64,
    lat: f64,
    geo: Geometry,
    looks: Vec<Look>,
    offsets: Vec<V>,
    surface: Vec<V>,
    nw: usize,
    grids: Vec<Option<nufft::Grid>>,
    wsum: Vec<f64>,
    target_delay: Vec<Vec<f64>>,
    owner: i32,
    bbox: Vec<f64>,
    span: f64,
    wtotal: Vec<f64>,
}

/// Geometry, imaging planes, LOLA sample points (root) and empty grids for one patch centre.
#[allow(clippy::too_many_arguments)]
fn setup_patch(
    raw: &[f64],
    terrain: &Terrain,
    o: &Options,
    centre: (f64, f64),
    name: String,
    world: &mpi::topology::SimpleCommunicator,
    axis: &[f64],
    _verbose: bool,
    owner: i32,
) -> Result<Patch> {
    // The owner rank holds the LOLA sample points and later forms and writes the image.
    let rank0 = world.rank() == owner;
    let side = axis.len();
    let (lon, lat) = (centre.0.to_radians().rem_euclid(std::f64::consts::TAU), centre.1.to_radians());
    let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
    let east = [-lon.sin(), lon.cos(), 0.];
    let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
    let p0 = terrain.point(up.map(|u| R * u));
    let on_surface = |x: f64, y: f64| -> V {
        let radius = x.hypot(y);
        let theta = radius / R;
        let scale = if radius > 0. { R * theta.sin() / radius } else { 1. };
        terrain.point([0, 1, 2].map(|k| R * theta.cos() * up[k] + scale * (x * east[k] + y * north[k])))
    };
    // Exact delay history of a simulated scatterer, fitted per block like the centre.
    let target_delay: Vec<Vec<f64>> = match o.simulate.map(|(x, y)| on_surface(x, y)) {
        Some(p) => raw
            .chunks_exact(13 * 36)
            .map(|block| fit(&block.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }.delay(p)).collect::<Vec<_>>()))
            .collect(),
        None => Vec::new(),
    };
    // Centre delay, gradient and incidence per 10-minute block, fitted on every rank.
    let basis = [east, north, up];
    let coef: Vec<[Vec<f64>; 5]> = raw
        .chunks_exact(13 * 36)
        .map(|block| {
            let frames: Vec<Frame> = block.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
            let tau: Vec<f64> = frames.iter().map(|f| f.delay(p0)).collect();
            let grad = |k: usize| -> Vec<f64> {
                frames
                    .iter()
                    .map(|f| (f.delay(add(p0, basis[k], STEP_KM)) - f.delay(add(p0, basis[k], -STEP_KM))) / (2. * STEP_KM))
                    .collect()
            };
            let mu: Vec<f64> = frames.iter().map(|f| f.incidence_cos(p0)).collect();
            [fit(&tau), fit(&grad(0)), fit(&grad(1)), fit(&grad(2)), fit(&mu)]
        })
        .collect();
    let geo = Geometry { coef };

    // Per-look imaging plane from the gradient history inside each Hann window.
    let len = o.look_s;
    let nlooks = look_count(len);
    let mut looks = vec![Look::default(); nlooks];
    for (k, lk) in looks.iter_mut().enumerate() {
        let ts: Vec<f64> = (0..=360).map(|i| look_start(k, len) + len * i as f64 / 360.).collect();
        let gs: Vec<(f64, V)> = ts.iter().map(|&t| (hann(t, k, len), geo.at(t).1)).collect();
        let (mut s11, mut s12, mut s22, mut r1, mut r2, mut me, mut mn, mut sw) = (0., 0., 0., 0., 0., 0., 0., 0.);
        for &(w, g) in &gs {
            s11 += w * g[0] * g[0];
            s12 += w * g[0] * g[1];
            s22 += w * g[1] * g[1];
            r1 += w * g[0] * g[2];
            r2 += w * g[1] * g[2];
            me += w * g[0];
            mn += w * g[1];
            sw += w;
        }
        let det = s11 * s22 - s12 * s12;
        ensure!(det.abs() > 0., "degenerate gradient history in look {k}");
        lk.a = (r1 * s22 - r2 * s12) / det;
        lk.b = (s11 * r2 - s12 * r1) / det;
        let (me, mn) = (me / sw, mn / sw);
        let m = me.hypot(mn);
        lk.xh = [me / m, mn / m];
        lk.yh = [-lk.xh[1], lk.xh[0]];
        lk.k0 = std::f64::consts::TAU * fc() * m;
        let (mut kx, mut ky, mut res) = (0f64, 0f64, 0f64);
        for &(w, g) in &gs {
            for f in [fc() - 0.5 * fs(), fc() + 0.5 * fs()] {
                let s = std::f64::consts::TAU * f;
                kx = kx.max((s * (g[0] * lk.xh[0] + g[1] * lk.xh[1]) - lk.k0).abs());
                ky = ky.max((s * (g[0] * lk.yh[0] + g[1] * lk.yh[1])).abs());
            }
            let r = std::f64::consts::TAU * fc() * (g[2] - lk.a * g[0] - lk.b * g[1]) * 10.;
            res += w * r * r;
        }
        lk.fold_phase_rms = (res / sw).sqrt();
        let (mut st, mut stt, mut sy, mut sty) = (0., 0., 0., 0.);
        let tm = look_start(k, len) + 0.5 * len;
        for (&t, &(w, g)) in ts.iter().zip(&gs) {
            let y = g[0] * lk.yh[0] + g[1] * lk.yh[1];
            st += w * (t - tm);
            stt += w * (t - tm) * (t - tm);
            sy += w * y;
            sty += w * (t - tm) * y;
        }
        let slope = (sty - st * sy / sw) / (stt - st * st / sw);
        lk.doppler_rate = std::f64::consts::TAU * fc() * slope;
        lk.delay_per_km = m;
        lk.dx = std::f64::consts::PI / (1.02 * kx);
        lk.dy = (std::f64::consts::PI / (1.02 * ky)).min(2.0);
    }

    // Fine LOLA surface samples (root only), image bounding boxes and fast-time window.
    let mut offsets: Vec<V> = Vec::new();
    let mut surface: Vec<V> = Vec::new();
    let mut bbox = vec![0f64; 4 * nlooks];
    let mut span = [0f64; 1];
    if rank0 {
        offsets.reserve(side * side);
        surface.reserve(side * side);
        for &y in axis {
            for &x in axis {
                let p = on_surface(x, y);
                let d = [p[0] - p0[0], p[1] - p0[1], p[2] - p0[2]];
                offsets.push([dot(d, east), dot(d, north), dot(d, up)]);
                surface.push(p);
            }
        }
        for (k, lk) in looks.iter().enumerate() {
            let (mut x0, mut x1, mut y0, mut y1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
            for d in &offsets {
                let (x, y) = lk.plane(*d);
                x0 = x0.min(x);
                x1 = x1.max(x);
                y0 = y0.min(y);
                y1 = y1.max(y);
            }
            bbox[4 * k..4 * k + 4].copy_from_slice(&[x0, x1, y0, y1]);
        }
        for t in (0..=2880).map(|i| 5. * i as f64) {
            let g = geo.at(t).1;
            for d in [offsets[0], offsets[side - 1], offsets[side * (side - 1)], offsets[side * side - 1]] {
                span[0] = span[0].max(dot(g, d).abs());
            }
        }
        for d in &offsets {
            span[0] = span[0].max(dot(geo.at(7200.).1, *d).abs());
        }
    }
    // Window and grid sizes are set after the boxes are shared (see run).
    let nw = 0;
    let grids = looks.iter().map(|_| None).collect();
    Ok(Patch {
        name,
        lon,
        lat,
        geo,
        looks,
        offsets,
        surface,
        nw,
        grids,
        wsum: vec![0.; nlooks],
        target_delay,
        owner,
        bbox,
        span: span[0],
        wtotal: Vec::new(),
    })
}

/// Read the patch centres: --centres FILE (lon_deg, lat_deg, index) or the single --centre.
fn centres(o: &Options) -> Result<Vec<((f64, f64), String)>> {
    match &o.centres {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            let (lon, lat, idx) = (read_vec(&h, "lon_deg")?, read_vec(&h, "lat_deg")?, read_vec(&h, "index")?);
            ensure!(lon.len() == lat.len() && lon.len() == idx.len(), "centre arrays differ in length");
            Ok(lon.into_iter().zip(lat).zip(idx).map(|(c, i)| (c, format!("patch-{:05}", i as usize))).collect())
        }
        None => {
            let name = o.name.clone().unwrap_or_else(|| format!("patch-{:.2}-{:.2}", o.centre.0, o.centre.1));
            Ok(vec![(o.centre, name)])
        }
    }
}

fn run(root: &Path, world: &mpi::topology::SimpleCommunicator, o: &Options) -> Result<()> {
    let mut list = centres(o)?;
    let single = list.len() == 1;
    ensure!(single || (o.simulate.is_none() && o.chips.is_none()), "--simulate and --chips need a single patch");
    let dir = o.out.clone().unwrap_or_else(|| root.join("moon-ldem-fft-patch-looks"));
    if !single {
        list.retain(|(_, name)| !dir.join(format!("{name}.h5")).exists());
    }
    let batch_size = o.patch_batch.unwrap_or(list.len().max(1));
    for (batch, chunk) in list.chunks(batch_size).enumerate() {
        if world.rank() == 0 {
            println!("Patch batch {}/{} ({} patches)", batch + 1, list.len().div_ceil(batch_size), chunk.len());
        }
        run_batch(root, world, o, chunk, single)?;
    }
    Ok(())
}

fn run_batch(
    root: &Path,
    world: &mpi::topology::SimpleCommunicator,
    o: &Options,
    list: &[((f64, f64), String)],
    single: bool,
) -> Result<()> {
    let t_start = std::time::Instant::now();
    let rank0 = world.rank() == 0;
    let epoch = exp().epoch;
    if let Some(w) = o.window {
        ensure!(w.0 >= 0. && w.1 <= span() && w.0 < w.1, "--window must lie inside the {:.0} s observation", span());
        WINDOW.set(w).ok();
    }
    ensure!(o.look_s <= window().1 - window().0, "--look-seconds exceeds the {:.0} s processed interval", window().1 - window().0);
    let g5 = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&g5, "frames")?;
    ensure!(raw.len() == exp().blocks() * 13 * 36, "sector-states.h5 frames do not match the experiment span");
    let mids = read_vec(&g5, "mid_frames")?;
    let mid_frames: Vec<Frame> = mids.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
    let dem_dir = std::env::var_os("LOLA_DEM_DIR").ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required"))?;
    let terrain = Terrain::open(Path::new(&dem_dir))?;
    let dir = o.out.clone().unwrap_or_else(|| root.join("moon-ldem-fft-patch-looks"));
    std::fs::create_dir_all(&dir)?;

    let side = o.cells * o.sub;
    let cell_km = o.cell_km;
    let fine = cell_km / o.sub as f64;
    let axis: Vec<f64> = (0..side).map(|i| -0.5 * o.cells as f64 * cell_km + (i as f64 + 0.5) * fine).collect();
    let len = o.look_s;
    let nlooks = look_count(len);
    let mut patches = Vec::new();
    let mut slot = 0i32;
    for (c, name) in list.iter().cloned() {
        // Batch runs skip patches already written, so an interrupted run can resume.
        if !single && dir.join(format!("{name}.h5")).exists() {
            continue;
        }
        let owner = slot % world.size();
        match setup_patch(&raw, &terrain, o, c, name.clone(), world, &axis, single, owner) {
            Ok(p) => {
                patches.push(p);
                slot += 1;
            }
            Err(e) => {
                if rank0 {
                    println!("{name}: skipped: {e:#}");
                }
            }
        }
    }
    if patches.is_empty() {
        if rank0 {
            println!("nothing to do");
        }
        return Ok(());
    }
    // Owners computed their LOLA samples independently; now share boxes and windows.
    for p in patches.iter_mut() {
        let owner = world.process_at_rank(p.owner);
        owner.broadcast_into(&mut p.bbox[..]);
        let mut span = [p.span];
        owner.broadcast_into(&mut span[..]);
        p.span = span[0];
        for (k, lk) in p.looks.iter_mut().enumerate() {
            let b = &p.bbox[4 * k..4 * k + 4];
            lk.xc = 0.5 * (b[0] + b[1]);
            lk.yc = 0.5 * (b[2] + b[3]);
            lk.nx = (((b[1] - b[0]) / lk.dx).ceil() as usize + 16).next_multiple_of(2);
            lk.ny = (((b[3] - b[2]) / lk.dy).ceil() as usize + 16).next_multiple_of(2);
        }
        p.nw = ((2. * (1.2 * p.span * fs() + 96.)).ceil() as usize).next_power_of_two();
        let grid_bytes: usize = p.looks.iter().map(|l| 4 * l.nx * l.ny * 8).sum();
        if world.rank() == p.owner {
            println!(
                "{}: centre {:.3} {:.3}; fast-time window {}; residual delay span {:.1} us; full grids {:.0} MB; worst fold phase rms at 10 km {:.2} rad",
                p.name, p.lon.to_degrees(), p.lat.to_degrees(), p.nw, p.span * 1e6, grid_bytes as f64 / 1e6,
                p.looks.iter().map(|l| l.fold_phase_rms).fold(0., f64::max)
            );
            if single {
                for (k, l) in p.looks.iter().enumerate() {
                    println!(
                        "look {:2}: grid {}x{} at {:.1} m x {:.1} m; fold a={:+.4} b={:+.4}; fold phase rms at 10 km height {:.3} rad",
                        k + 1, l.nx, l.ny, 1e3 * l.dx, 1e3 * l.dy, l.a, l.b, l.fold_phase_rms
                    );
                }
            }
        }
    }

    // Scattering-law gains and station elevation, as in focus-patch-looks.
    let law_path = o.law.clone().unwrap_or_else(|| root.join("scattering-law.h5"));
    let mut law = read_vec(&hdf5::File::open(&law_path)?, "parameters")?;
    scatter::complete_end_bins(&mut law)?;
    ensure!(law.len() == 90);
    let reference = scatter::law(45., &law);
    let gains: Vec<f64> = (0..=9000).map(|i| (reference / scatter::law(i as f64 / 100., &law)).sqrt()).collect();
    let gain = |mu: f64| {
        let angle = mu.clamp(0., 1.).acos().to_degrees() * 100.;
        let gi = (angle.floor() as usize).min(8999);
        gains[gi] + (angle - gi as f64) * (gains[gi + 1] - gains[gi])
    };
    // Without an inventory (e.g. a remote receiver), no elevation gain is applied (90 degrees).
    let inventory: Vec<Entry> = match std::fs::read(root.join("inventory-rust.json")) {
        Ok(b) => serde_json::from_slice(&b)?,
        Err(_) => Vec::new(),
    };
    let mut pointing: Vec<_> = inventory.iter().flat_map(|e| [(e.first.utc, e.first.el), (e.last.utc, e.last.el)]).collect();
    if pointing.is_empty() {
        pointing = vec![(-1e12, 90.), (1e12, 90.)];
    }
    pointing.sort_by(|a, b| a.0.total_cmp(&b.0));
    pointing.dedup_by(|a, b| a.0 == b.0);
    // Optional common per-pulse phase correction (radians added to every motion-compensated pulse).
    let correction: Option<(Vec<f64>, Vec<f64>)> = match &o.phase {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            let (t, v) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
            ensure!(t.len() == v.len() && t.len() >= 2 && t.windows(2).all(|w| w[1] > w[0]), "bad phase correction");
            Some((t, v))
        }
        None => None,
    };

    let mask: Vec<f64> = match &o.pulse_mask {
        Some(p) => read_pulse_mask(p)?,
        None => Vec::new(),
    };
    let mut masked_pulses = 0usize;
    let mut planner = FftPlanner::new();
    let mut plans: std::collections::HashMap<usize, std::sync::Arc<dyn rustfft::Fft<f64>>> = std::collections::HashMap::new();
    for p in &patches {
        plans.entry(p.nw).or_insert_with(|| planner.plan_fft_forward(p.nw));
    }
    let max_nw = patches.iter().map(|p| p.nw).max().unwrap();
    let mut win = vec![C::default(); max_nw];
    let t_read = std::time::Instant::now();
    if rank0 {
        let bytes: u128 = patches.iter().flat_map(|p| &p.looks)
            .map(|lk| nufft::Grid::allocation_bytes(lk.nx, lk.ny)).sum();
        println!("Grid storage ceiling: {:.2} GiB per rank, {:.2} GiB across {} ranks (excludes input and FFT scratch)",
            bytes as f64 / 1073741824., bytes as f64 * world.size() as f64 / 1073741824., world.size());
    }
    let mut used = 0usize;
    let simulate = o.simulate.is_some();
    // Real data: every rank reads a contiguous slice of pulse rows from all 128 shards, so its
    // pulses span a short time interval and touch only a few looks (grids allocated lazily).
    let shards: Vec<usize> = if simulate { vec![world.rank() as usize] } else { (0..exp().echo_shards).collect() };
    for shard in shards {
        let mut absolute = false;
        let (time, gate, fd, ns, voltage) = if simulate {
            // Synthetic 2 Hz pulses interleaved across ranks; the gate centres the patch.
            let ns = (0.018 * fs()).round() as usize;
            let time: Vec<f64> = (0..(2. * span()) as usize).skip(world.rank() as usize).step_by(world.size() as usize).map(|i| epoch + 0.5 * i as f64 + 0.25).collect();
            let gate: Vec<f64> = time.iter().map(|&u| patches[0].geo.at(u - epoch).0.rem_euclid(ipp()) - 0.5 * ns as f64 / fs()).collect();
            (time.clone(), gate, vec![0.; time.len()], ns, Vec::new())
        } else {
            let h = hdf5::File::open(root.join(&exp().echo_dir).join(format!("rank-{shard:03}.h5")))?;
            let scalar = |k: &str| -> Result<f64> { if h.link_exists(k) { Ok(read_vec(&h, k)?[0]) } else { Ok(h.attr(k)?.read_scalar::<f64>()?) } };
            ensure!((scalar("sample_rate_hz")? - fs()).abs() < 1.);
            // Shards with absolute gate delays (remote receivers) carry the carrier in the layout only.
            absolute = h.link_exists("gate_delay_s");
            if !absolute {
                ensure!((scalar("carrier_hz")? - fc()).abs() < 1.);
            }
            let ds = h.dataset(&o.echo_dataset)?;
            let (rows, ns) = (ds.shape()[0], ds.shape()[1]);
            let size = world.size() as usize;
            let r = world.rank() as usize;
            let (a, b) = (r * rows / size, (r + 1) * rows / size);
            if a == b {
                continue;
            }
            let slice = |v: Vec<f64>| v[a..b].to_vec();
            let utc = slice(read_vec(&h, "utc_s")?);
            let gate = slice(read_vec(&h, if absolute { "gate_delay_s" } else { "gate_start_s" })?);
            let fd = if h.link_exists("removed_doppler_hz") { slice(read_vec(&h, "removed_doppler_hz")?) } else { vec![0.; utc.len()] };
            // Pulses flagged invalid (window outside the recorded stream) are skipped via NaN time.
            let utc = if h.link_exists("valid") {
                let v: Vec<i8> = h.dataset("valid")?.read_raw()?;
                utc.iter().zip(&v[a..b]).map(|(u, ok)| if *ok != 0 { *u } else { f64::NAN }).collect()
            } else {
                utc
            };
            // A short window often lies entirely outside this rank's slice of a shard.
            let (lo, hi) = window();
            if !utc.iter().any(|&t| (lo..hi).contains(&(t - epoch))) {
                continue;
            }
            let volts: Vec<f32> = ds
                .read_slice::<f32, _, ndarray::Ix3>((a..b, .., ..))?
                .into_iter()
                .collect();
            (utc, gate, fd, ns, volts)
        };
        for (i, &utc) in time.iter().enumerate() {
            if utc.is_nan() {
                continue;
            }
            let t = utc - epoch;
            if !(window().0..window().1).contains(&t) {
                continue;
            }
            if !simulate && is_masked(&mask, utc) {
                masked_pulses += 1;
                continue;
            }
            let pk = pointing.partition_point(|v| v.0 <= utc).saturating_sub(1).min(pointing.len() - 2);
            let frac = ((utc - pointing[pk].0) / (pointing[pk + 1].0 - pointing[pk].0)).clamp(0., 1.);
            let el = (pointing[pk].1 + frac * (pointing[pk + 1].1 - pointing[pk].1)).to_radians();
            ensure!(el.sin() > 0., "nonvisible station elevation");
            let scan_gain = el.sin().powf(-1.37);
            let extra = correction.as_ref().map_or(0., |(ct, cv)| interp(ct, cv, utc));
            let latest = ((t - window().0) / (0.5 * len)) as usize;
            for p in patches.iter_mut() {
                // Geometry at the pulse time corrected by the time-tag offset.
                let (tau0, g, mu0) = p.geo.at(t + o.time_offset);
                if mu0 <= 0. {
                    continue;
                }
                let amp0 = scan_gain * gain(mu0);
                let nw = p.nw;
                // Absolute gates: the full two-way delay maps to fast time (no wrap by the IPP).
                let delay0 = if absolute { tau0 } else { tau0.rem_euclid(ipp()) };
                // Instrumental group-delay bias moves the echo in fast time but not the carrier phase.
                let n0 = (delay0 + o.delay_bias - gate[i]) * fs();
                let start = lunar_sar::fast_time::window_start(n0, nw);
                let w = &mut win[..nw];
                if simulate {
                    // Band-limited unit echo at the scatterer's exact delay and carrier phase.
                    let block = ((t / 600.) as usize).min(p.target_delay.len() - 1);
                    let tau = eval(&p.target_delay[block], ((t - 600. * block as f64 - 300.) / 300.).clamp(-1., 1.));
                    let delay = if absolute { tau } else { tau.rem_euclid(ipp()) };
                    let np = (delay + o.delay_bias - gate[i]) * fs();
                    let phase = -std::f64::consts::TAU * (fc() * (tau - 2.4) + fd[i] * delay).rem_euclid(1.);
                    for (m, z) in w.iter_mut().enumerate() {
                        let u = (start + m as i64) as f64 - np;
                        let sinc = if u.abs() < 1e-9 { 1. } else { (std::f64::consts::PI * u).sin() / (std::f64::consts::PI * u) };
                        *z = C::from_polar(sinc, phase);
                    }
                } else {
                    let row = &voltage[i * ns * 2..(i + 1) * ns * 2];
                    for (m, z) in w.iter_mut().enumerate() {
                        let n = start + m as i64;
                        *z = if (0..ns as i64).contains(&n) {
                            let n = n as usize;
                            C::new(row[2 * n] as f64, row[2 * n + 1] as f64)
                        } else {
                            C::default()
                        };
                    }
                }
                plans[&nw].process(w);
                let phi0 = std::f64::consts::TAU * (fc() * (tau0 - 2.4) + fd[i] * delay0).rem_euclid(1.) + extra;
                let shift = (start as f64 - n0) / fs();
                for look in latest.saturating_sub(1)..=latest.min(nlooks - 1) {
                    let hw = hann(t, look, len);
                    if hw <= 0. {
                        continue;
                    }
                    p.wsum[look] += hw * hw;
                    let lk = p.looks[look];
                    let (gx, gy) = (g[0] * lk.xh[0] + g[1] * lk.xh[1], g[0] * lk.yh[0] + g[1] * lk.yh[1]);
                    let grid = p.grids[look].get_or_insert_with(|| nufft::Grid::new(lk.nx, lk.ny, lk.dx, lk.dy));
                    let scale = hw * amp0 / nw as f64;
                    for (k, z) in w.iter().enumerate() {
                        let f = lunar_sar::fast_time::baseband_hz(k, nw, fs());
                        let s = std::f64::consts::TAU * (fc() + fd[i] + f);
                        let (kx, ky) = (s * gx - lk.k0, s * gy);
                        // Centre the window on the reference delay, apply the RF Jacobian, remove the
                        // reference carrier phase and move the image origin to the grid centre.
                        let phase = phi0 + lunar_sar::fast_time::reference_phase(f, shift) + kx * lk.xc + ky * lk.yc;
                        grid.add(kx, ky, *z * C::from_polar(scale * (1. + (f + fd[i]) / fc()), phase));
                    }
                }
            }
            used += 1;
        }
    }
    let mut total_used = 0usize;
    world.all_reduce_into(&used, &mut total_used, SystemOperation::sum());
    let mut total_masked = 0usize;
    world.all_reduce_into(&masked_pulses, &mut total_masked, SystemOperation::sum());
    if rank0 {
        println!("{total_used} pulses gridded ({total_masked} masked) into {} patches in {:.0} s", patches.len(), t_read.elapsed().as_secs_f64());
    }

    let chip_points: Vec<(f64, f64)> = match &o.chips {
        Some(p) => {
            let h = hdf5::File::open(p)?;
            read_vec(&h, "east_km")?.into_iter().zip(read_vec(&h, "north_km")?).collect()
        }
        None => Vec::new(),
    };
    let chip_half = (o.chip_half_km / fine).round() as i64;
    let chip_w = (2 * chip_half + 1) as usize;
    let half_box = 120usize; // fine samples either side of a simulated target
    // Reduce every patch's grids onto its owner first (collective), then image independently.
    for p in patches.iter_mut() {
        let mut wtotal = vec![0f64; nlooks];
        world.all_reduce_into(&p.wsum[..], &mut wtotal[..], SystemOperation::sum());
        p.wtotal = wtotal;
        for k in 0..nlooks {
            let lk = p.looks[k];
            let mine = p.grids[k].take().unwrap_or_else(|| nufft::Grid::new(lk.nx, lk.ny, lk.dx, lk.dy));
            let root_proc = world.process_at_rank(p.owner);
            if world.rank() == p.owner {
                let mut grid = mine;
                let mut sum = vec![0f32; grid.as_f32().len()];
                root_proc.reduce_into_root(grid.as_f32(), &mut sum[..], SystemOperation::sum());
                grid.as_f32_mut().copy_from_slice(&sum);
                p.grids[k] = Some(grid);
            } else {
                root_proc.reduce_into(mine.as_f32(), SystemOperation::sum());
            }
        }
    }
    for p in patches.iter_mut() {
        let rank0 = world.rank() == p.owner;
        if !rank0 {
            continue;
        }
        let wtotal = p.wtotal.clone();
        let mut power = vec![f64::NAN; nlooks * o.cells * o.cells];
        let mut chips: Vec<f32> = Vec::new();
        let mut psf: Vec<f64> = Vec::new();
        let mut psf_z: Vec<f64> = Vec::new();
        let mut field: Vec<f32> = Vec::new();
        let mut field_x: Vec<f32> = Vec::new();
        let mut look_k0: Vec<f64> = Vec::new();
        let mut layover = vec![0f64; 2 * nlooks];
        for k in 0..nlooks {
            let lk = p.looks[k];
            let grid = p.grids[k].take().expect("owner holds the reduced grid");
            let img = upsample(&grid.image(), lk.nx, lk.ny);
            drop(grid);
            let (mx, my) = (2 * lk.nx, 2 * lk.ny);
            let tm = look_start(k, len) + 0.5 * len;
            let (_, _, mu0) = p.geo.at(tm);
            let g0 = gain(mu0);
            let view = &mid_frames[((tm / 600.) as usize).min(mid_frames.len() - 1)];
            let mut fine_power = vec![f64::NAN; side * side];
            let mut fine_z = if o.simulate.is_some() || o.complex { vec![[f64::NAN; 2]; side * side] } else { Vec::new() };
            let mut fine_x = if o.complex { vec![f32::NAN; side * side] } else { Vec::new() };
            for (idx, d) in p.offsets.iter().enumerate() {
                // Facets tilted away from the radar (mu <= 0) keep their measured power without a
                // local-incidence correction instead of being dropped from the image.
                let mu = view.incidence_cos(p.surface[idx]);
                let (x, y) = lk.plane(*d);
                if !fine_x.is_empty() {
                    fine_x[idx] = x as f32;
                }
                let u = (x - lk.xc) / (0.5 * lk.dx) + lk.nx as f64;
                let v = (y - lk.yc) / (0.5 * lk.dy) + lk.ny as f64;
                let (i0, j0) = (u.floor(), v.floor());
                if i0 < 0. || j0 < 0. || i0 as usize + 1 >= mx || j0 as usize + 1 >= my {
                    continue;
                }
                let (fu, fv) = (u - i0, v - j0);
                let (i0, j0) = (i0 as usize, j0 as usize);
                let z = img[j0 * mx + i0] * ((1. - fu) * (1. - fv))
                    + img[j0 * mx + i0 + 1] * (fu * (1. - fv))
                    + img[(j0 + 1) * mx + i0] * ((1. - fu) * fv)
                    + img[(j0 + 1) * mx + i0 + 1] * (fu * fv);
                let ratio = if mu > 0. { gain(mu) / g0 } else { 1. };
                fine_power[idx] = z.norm_sqr() / wtotal[k] * ratio * ratio;
                if !fine_z.is_empty() {
                    let sc = ratio / wtotal[k].sqrt();
                    fine_z[idx] = [z.re as f64 * sc, z.im as f64 * sc];
                }
            }
            if o.complex {
                field.extend(fine_z.iter().flat_map(|z| [z[0] as f32, z[1] as f32]));
                field_x.extend_from_slice(&fine_x);
                look_k0.push(lk.k0);
            }
            for &(cx, cy) in &chip_points {
                let ci = ((cx - axis[0]) / fine).round() as i64;
                let cj = ((cy - axis[0]) / fine).round() as i64;
                for j in cj - chip_half..=cj + chip_half {
                    for i in ci - chip_half..=ci + chip_half {
                        let inside = (0..side as i64).contains(&i) && (0..side as i64).contains(&j);
                        chips.push(if inside { fine_power[j as usize * side + i as usize] as f32 } else { f32::NAN });
                    }
                }
            }
            if let Some((sx, sy)) = o.simulate {
                let ci = ((sx - axis[0]) / fine).round() as i64;
                let cj = ((sy - axis[0]) / fine).round() as i64;
                for j in cj - half_box as i64..=cj + half_box as i64 {
                    for i in ci - half_box as i64..=ci + half_box as i64 {
                        let inside = (0..side as i64).contains(&i) && (0..side as i64).contains(&j);
                        psf.push(if inside { fine_power[j as usize * side + i as usize] } else { f64::NAN });
                        psf_z.extend(if inside { fine_z[j as usize * side + i as usize] } else { [f64::NAN; 2] });
                    }
                }
            }
            for cy in 0..o.cells {
                for cx in 0..o.cells {
                    let mut acc = 0.;
                    let mut ok = true;
                    for sy in 0..o.sub {
                        for sx in 0..o.sub {
                            let v = fine_power[(cy * o.sub + sy) * side + cx * o.sub + sx];
                            ok &= v.is_finite();
                            acc += v;
                        }
                    }
                    if ok {
                        power[(k * o.cells + cy) * o.cells + cx] = acc / (o.sub * o.sub) as f64;
                    }
                }
            }
            layover[2 * k] = lk.a;
            layover[2 * k + 1] = lk.b;
        }
        // Free this patch's grids before the next one is imaged.
        p.grids = Vec::new();
        if !rank0 {
            continue;
        }
        let looks = &p.looks;
        let temp = dir.join(format!("{}.tmp.h5", p.name));
        let out = hdf5::File::create(&temp)?;
        out.new_dataset::<f64>().shape((nlooks, o.cells, o.cells)).create("normalized_look_power")?.write_raw(&power)?;
        let cells: Vec<f64> = (0..o.cells).map(|i| -0.5 * o.cells as f64 * cell_km + (i as f64 + 0.5) * cell_km).collect();
        save_vec(&out, "east_km", &cells)?;
        save_vec(&out, "north_km", &cells)?;
        save_vec(&out, "centre_lon_lat_deg", &[p.lon.to_degrees(), p.lat.to_degrees()])?;
        let utc: Vec<f64> = (0..nlooks).flat_map(|k| [epoch + look_start(k, len), epoch + look_start(k, len) + len]).collect();
        save_vec(&out, "utc_look_start_end_s", &utc)?;
        save_vec(&out, "height_fold_a_b", &layover)?;
        save_vec(&out, "grid_spacing_km", &looks.iter().flat_map(|l| [l.dx, l.dy]).collect::<Vec<_>>())?;
        save_vec(&out, "range_axis_east_north", &looks.iter().flat_map(|l| l.xh).collect::<Vec<_>>())?;
        save_vec(&out, "doppler_rate_rad_per_km_s", &looks.iter().map(|l| l.doppler_rate).collect::<Vec<_>>())?;
        save_vec(&out, "range_delay_s_per_km", &looks.iter().map(|l| l.delay_per_km).collect::<Vec<_>>())?;
        save_vec(&out, "look_seconds", &[len])?;
        save_vec(&out, "time_offset_s", &[o.time_offset])?;
        save_vec(&out, "delay_bias_s", &[o.delay_bias])?;
        save_vec(&out, "phase_correction_applied", &[if o.phase.is_some() { 1. } else { 0. }])?;
        save_vec(&out, "pulse_mask_applied", &[if o.pulse_mask.is_some() { 1. } else { 0. }])?;
        save_vec(&out, "fold_phase_rms_rad_at_10km", &looks.iter().map(|l| l.fold_phase_rms).collect::<Vec<_>>())?;
        save_vec(&out, "scattering_law_parameters", &law)?;
        if !chip_points.is_empty() {
            out.new_dataset::<f32>().shape((nlooks, chip_points.len(), chip_w, chip_w)).create("chip_fine_power")?.write_raw(&chips)?;
            save_vec(&out, "chip_east_north_km", &chip_points.iter().flat_map(|c| [c.0, c.1]).collect::<Vec<_>>())?;
            save_vec(&out, "chip_fine_spacing_km", &[fine])?;
        }
        if let Some((sx, sy)) = o.simulate {
            let w = 2 * half_box + 1;
            out.new_dataset::<f64>().shape((nlooks, w, w)).create("simulated_fine_power")?.write_raw(&psf)?;
            out.new_dataset::<f64>().shape((nlooks, w, w, 2)).create("simulated_fine_field_re_im")?.write_raw(&psf_z)?;
            save_vec(&out, "simulated_target_east_north_km", &[sx, sy])?;
            save_vec(&out, "simulated_fine_spacing_km", &[fine])?;
            text(&out, "simulation", "Unit point scatterer synthesised with its own exact delay and carrier phase; fine power is centred on the nominal target sample. simulated_fine_field_re_im is the complex focused field (real, imaginary) on the same grid, with the power normalisation of simulated_fine_power.")?;
        }
        if o.complex {
            out.new_dataset::<f32>().shape((nlooks, side, side, 2)).create("look_field_re_im")?.write_raw(&field)?;
            save_vec(&out, "look_field_spacing_km", &[fine])?;
            out.new_dataset::<f32>().shape((nlooks, side, side)).create("look_plane_x_km")?.write_raw(&field_x)?;
            save_vec(&out, "look_k0_rad_per_km", &look_k0)?;
            text(&out, "look_field", "Complex focused field (real, imaginary) of every look at the fine LOLA surface samples (row = north, column = east), with the scaling of the look power before cell pooling. The field is demodulated by each look's own reference wavenumber look_k0_rad_per_km along the look-plane coordinate look_plane_x_km; restore exp(+-i k0 x) before summing looks coherently.")?;
        }
        text(&out, "surface_model", &surface_model(&terrain))?;
        text(&out, "terrain_label", &terrain.label)?;
        text(&out, "power_pooling", &format!("Each {:.0} m square averages {} image samples spaced {:.1} m in linear power within its own look. Cells require support at all samples.", 1e3 * cell_km, o.sub * o.sub, 1e3 * fine))?;
        text(&out, "processing", &format!("Centre-referenced motion compensation: each pulse is shifted and phase-rotated to remove the exact CSPICE two-way delay and carrier phase of the LOLA patch-centre point. Residual delays are linearised in the 3-D offset from the centre; height is folded into the imaging plane per look by a least-squares fit of the up-gradient to the east/north gradients. Samples at k = 2 pi (fc + fd + f) g(t) are gridded with a Kaiser-Bessel NUFFT (oversampling 2, width 6), imaged, upsampled twofold and bilinearly read out at LOLA surface points. Echo dataset {} sampled at {:.3} MHz, {:.0} MHz carrier with the positive RF radial weighting, Hann looks with 50 percent overlap (length in look_seconds), no temporal averaging. Scattering normalization uses the centre incidence per pulse and a per-pixel incidence ratio at each look's mid-time; facets tilted away from the radar keep the centre normalization. Image sampling is not a resolution claim.", o.echo_dataset, fs() / 1e6, fc() / 1e6))?;
        save_vec(&out, "carrier_hz", &[fc()])?;
        save_vec(&out, "sample_rate_hz", &[fs()])?;
        text(&out, "scattering_law_source", &law_path.to_string_lossy())?;
        drop(out);
        std::fs::rename(&temp, dir.join(format!("{}.h5", p.name)))?;
        p.offsets = Vec::new();
        p.surface = Vec::new();
    }
    if world.rank() == 0 {
        println!("total {:.0} s", t_start.elapsed().as_secs_f64());
    }
    Ok(())
}

fn surface_model(t: &Terrain) -> String {
    let global = format!("LOLA LDEM_{:.0}", t.pixels_per_degree());
    let model = if t.regional_pixels_per_degree() > 0. {
        format!("LOLA LDEM_{:.0} regional tiles where they cover all bilinear neighbours, else {global}", t.regional_pixels_per_degree())
    } else {
        global
    };
    format!("Bilinearly interpolated {model} radial surface in Moon_ME (DE440 ME421-aligned frame)")
}

fn options() -> Result<Options> {
    let a: Vec<String> = std::env::args().skip(2).collect();
    let mut o = Options { centre: (f64::NAN, f64::NAN), law: None, out: None, name: None, sub: 14, simulate: None, phase: None, pulse_mask: None, look_s: 1800., window: None, cell_km: 0.5, time_offset: 0., delay_bias: 0., chips: None, chip_half_km: 2., centres: None, patch_batch: None, cells: CELLS, echo_dataset: "complex_echo".into(), complex: false };
    let mut i = 0;
    let value = |i: usize| a.get(i + 1).cloned().ok_or_else(|| anyhow::anyhow!("{} needs a value", a[i]));
    while i < a.len() {
        match a[i].as_str() {
            "--centre" => {
                let lon: f64 = value(i)?.parse()?;
                let lat: f64 = a.get(i + 2).ok_or_else(|| anyhow::anyhow!("--centre LON LAT"))?.parse()?;
                o.centre = (lon, lat);
                i += 2;
            }
            "--law" => {
                o.law = Some(value(i)?.into());
                i += 1;
            }
            "--out" => {
                o.out = Some(value(i)?.into());
                i += 1;
            }
            "--name" => {
                o.name = Some(value(i)?);
                i += 1;
            }
            "--patch-batch" => {
                let limit = value(i)?.parse()?;
                ensure!(limit > 0, "--patch-batch must be positive");
                o.patch_batch = Some(limit);
                i += 1;
            }
            "--centres" => {
                o.centres = Some(value(i)?.into());
                i += 1;
            }
            "--chips" => {
                o.chips = Some(value(i)?.into());
                i += 1;
            }
            "--chip-half-km" => {
                o.chip_half_km = value(i)?.parse()?;
                i += 1;
            }
            "--delay-bias" => {
                o.delay_bias = value(i)?.parse()?;
                i += 1;
            }
            "--time-offset" => {
                o.time_offset = value(i)?.parse()?;
                i += 1;
            }
            "--echo-dataset" => {
                o.echo_dataset = value(i)?.to_string();
                i += 1;
            }
            "--cells" => {
                o.cells = value(i)?.parse()?;
                ensure!((16..=4096).contains(&o.cells), "--cells must be 16..4096");
                i += 1;
            }
            "--cell-km" => {
                o.cell_km = value(i)?.parse()?;
                ensure!(o.cell_km > 0. && o.cell_km <= 5., "--cell-km must be in (0, 5]");
                i += 1;
            }
            "--look-seconds" => {
                o.look_s = value(i)?.parse()?;
                ensure!(o.look_s >= 5., "--look-seconds must be at least 5");
                i += 1;
            }
            "--window" => {
                let a0: f64 = value(i)?.parse()?;
                let a1: f64 = a.get(i + 2).ok_or_else(|| anyhow::anyhow!("--window START END"))?.parse()?;
                o.window = Some((a0, a1));
                i += 2;
            }
            "--phase" => {
                o.phase = Some(value(i)?.into());
                i += 1;
            }
            "--pulse-mask" => {
                o.pulse_mask = Some(value(i)?.into());
                i += 1;
            }
            "--sub" => {
                o.sub = value(i)?.parse()?;
                ensure!(o.sub >= 1);
                i += 1;
            }
            "--complex" => o.complex = true,
            "--simulate" => {
                let e: f64 = value(i)?.parse()?;
                let n: f64 = a.get(i + 2).ok_or_else(|| anyhow::anyhow!("--simulate E N"))?.parse()?;
                o.simulate = Some((e, n));
                i += 2;
            }
            v => anyhow::bail!("unrecognised argument {v}"),
        }
        i += 1;
    }
    ensure!(o.centres.is_some() || (o.centre.0.is_finite() && o.centre.1.is_finite()), "--centre LON LAT or --centres FILE is required");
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
