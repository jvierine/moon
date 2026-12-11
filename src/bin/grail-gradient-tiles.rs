//! GRAIL Bouguer gravity gradients on the globe viewer's tile pyramid.
//!
//! grail-gradient-tiles SHA_TAB OUT_DIR [--level L] [--nmin N] [--taper N1:N2] [--radius KM]
//!                      [--threads N] [--anomaly] [--frame pa|me] [--compare PDS_IMG]
//!                      [--component xx|yy|xy|v|vr]
//!
//! SHA_TAB is a PDS GRAIL SHADR spherical-harmonic gravity model in ASCII (here the GRGM1200A
//! Bouguer potential, gggrx_1200a_bouguer_sha.tab: 4-pi fully normalised coefficients, no
//! Condon-Shortley phase, header R0 [km], GM [km^3/s^2], ..., lmax).
//!
//! The gradient tensor of the band-limited Bouguer potential V is synthesised directly at the
//! pixel centres of the viewer's finest level (simple cylindrical, level L has 2^(L+1) x 2^L tiles
//! of 180 x 180 pixels, column 0 at 180 W, row 0 at 90 N) on a sphere of radius --radius. This
//! is a point evaluation of a continuous field, not a binning, so the cylindrical grid only
//! samples the display. In the local north-east frame (x along colatitude, y east):
//!   Vxx = V_r/r + V_tt/r^2
//!   Vyy = V_r/r + cot(t) V_t/r^2 + V_ll/(r^2 sin^2 t)
//!   Vxy = (V_tl - cot(t) V_l)/(r^2 sin t)
//! The mapped quantity follows Andrews-Hanna et al. (2013, Science 339, 675): the eigenvalue of
//! the 2 x 2 horizontal tensor with the largest magnitude, with its sign. Here the sign is
//! chosen so that a local mass excess is positive, that is the eigenvalue of -[Vxx Vxy; Vxy Vyy]
//! for the geodetic potential V = GM/r + ... . Unit: Eotvos (1 E = 1e-9 s^-2).
//!
//! Degree weights: 0 below --nmin (default 6), 1 up to N1, a raised-cosine taper to 0 at N2
//! (default 650:670, i.e. about degree 660, a half-wavelength of about 8 km at the surface).
//! With --anomaly the radial Bouguer gravity anomaly (mGal) is synthesised instead, with the
//! same weights, to check the synthesis against the PDS map products.
//!
//! Frames: GRGM1200A is expressed in the DE430 lunar principal-axes (PA) frame; the viewer's
//! layers (LROC WAC, radar maps) are in the mean-Earth/polar-axis (ME) frame. The field is
//! synthesised on the PA grid and then interpolated bilinearly to the ME pixel centres, with the
//! constant PA-ME rotation of the NAIF frame kernel moon_de440_250416.tf (frame
//! MOON_ME_DE440_ME421: angles 67.8526, 78.6944, 0.2785 arcsec about axes 3, 2, 1; DE430 and
//! DE440 principal axes differ by far less than a pixel). The shift is about 0.6 km. --frame pa
//! skips the rotation. --compare reads a PDS GRAIL map product (IEEE float32 LSB, 16 pixels per
//! degree, row 0 at 90 N, column 0 at 0 E, PA frame) and prints its difference from the
//! synthesised field (use with --anomaly --frame pa --level 4).
//!
//! --component writes one raw tensor component (s^-2; v: potential in km^2/s^2; vr: V_r/r)
//! instead of the eigenvalue, for finite-difference checks of the synthesis.
//!
//! Output: OUT_DIR/grail-gradient.h5 (the finest-level field, float32, with its geometry and
//! weights) and the 8-bit tile pyramid OUT_DIR/{z}/{x}_{y}.bin with meta.json and index.json.
//! Coarser levels average 2 x 2 pixels of the floating-point field before quantisation.
use anyhow::{bail, ensure, Context, Result};
use num_complex::Complex64;
use rustfft::FftPlanner;
use std::{f64::consts::PI, path::Path};

const T: usize = 180;

struct Model {
    r0: f64,
    gm: f64,
    nmax: usize,
    c: Vec<f64>,
    s: Vec<f64>,
}

fn idx(n: usize, m: usize) -> usize {
    n * (n + 1) / 2 + m
}

fn read_sha(path: &str, nmax: usize) -> Result<Model> {
    let text = std::fs::read_to_string(path).with_context(|| format!("reading {path}"))?;
    let mut lines = text.lines();
    let head: Vec<f64> = lines
        .next()
        .context("empty SHA file")?
        .split(',')
        .map(|v| v.trim().parse::<f64>())
        .collect::<Result<_, _>>()
        .context("SHA header")?;
    ensure!(head.len() >= 6, "SHA header has {} fields", head.len());
    let (r0, gm, lmax) = (head[0], head[1], head[3] as usize);
    ensure!(head[5] as i64 == 1, "SHA coefficients are not fully normalised");
    ensure!(lmax >= nmax, "model degree {lmax} below the requested {nmax}");
    let mut c = vec![0.; idx(nmax, nmax) + 1];
    let mut s = vec![0.; idx(nmax, nmax) + 1];
    let mut seen = 0usize;
    for l in lines {
        let f: Vec<&str> = l.split(',').map(str::trim).collect();
        if f.len() < 4 {
            continue;
        }
        let (n, m): (usize, usize) = (f[0].parse()?, f[1].parse()?);
        if n > nmax {
            break;
        }
        c[idx(n, m)] = f[2].parse()?;
        s[idx(n, m)] = f[3].parse()?;
        seen += 1;
    }
    ensure!(seen + 3 >= idx(nmax, nmax) + 1, "SHA file ends before degree {nmax} ({seen} coefficients)");
    Ok(Model { r0, gm, nmax, c, s })
}

fn weights(nmax: usize, nmin: usize, n1: usize, n2: usize) -> Vec<f64> {
    (0..=nmax)
        .map(|n| {
            if n < nmin || n >= n2 {
                0.
            } else if n <= n1 {
                1.
            } else {
                0.5 * (1. + (PI * (n - n1) as f64 / (n2 - n1) as f64).cos())
            }
        })
        .collect()
}

/// Per-order latitude sums for one colatitude: for the cosine (index 0) and sine (index 1)
/// coefficients, s1 = sum q P, s2 = sum q (n+1) P, s3 = sum q n(n+1) P, d1 = sum q dP/dt.
struct Sums {
    s1: [Vec<f64>; 2],
    s2: [Vec<f64>; 2],
    s3: [Vec<f64>; 2],
    d1: [Vec<f64>; 2],
}

/// Recursion coefficients for the fully normalised associated Legendre functions.
struct Rec {
    a: Vec<f64>,
    b: Vec<f64>,
    f: Vec<f64>,
}

fn recursion(nmax: usize) -> Rec {
    let len = idx(nmax, nmax) + 1;
    let (mut a, mut b, mut f) = (vec![0.; len], vec![0.; len], vec![0.; len]);
    for m in 0..=nmax {
        for n in m..=nmax {
            let (nf, mf) = (n as f64, m as f64);
            if n > m {
                a[idx(n, m)] = ((2. * nf - 1.) * (2. * nf + 1.) / ((nf - mf) * (nf + mf))).sqrt();
                b[idx(n, m)] = if n > m + 1 {
                    ((2. * nf + 1.) * (nf + mf - 1.) * (nf - mf - 1.) / ((nf - mf) * (nf + mf) * (2. * nf - 3.))).sqrt()
                } else {
                    0.
                };
                f[idx(n, m)] = ((nf * nf - mf * mf) * (2. * nf + 1.) / (2. * nf - 1.)).sqrt();
            }
        }
    }
    Rec { a, b, f }
}

/// Latitude sums at colatitude t, with degree factors q[n]. The Legendre values are carried with
/// a separate power-of-two exponent so the sectoral terms do not underflow near the poles.
fn sums(t: f64, model: &Model, rec: &Rec, q: &[f64]) -> Sums {
    let nmax = model.nmax;
    let z = || [vec![0.; nmax + 1], vec![0.; nmax + 1]];
    let mut out = Sums { s1: z(), s2: z(), s3: z(), d1: z() };
    let (c, s) = (t.cos(), t.sin());
    const BIG: f64 = 1.0715086071862673e301; // 2^1000
    const STEP: i32 = 400;
    let up = 2f64.powi(STEP);
    let down = 2f64.powi(-STEP);
    let (mut pmm, mut emm) = (1f64, 0i32);
    for m in 0..=nmax {
        if m == 1 {
            pmm *= s * 3f64.sqrt();
        } else if m > 1 {
            pmm *= s * ((2. * m as f64 + 1.) / (2. * m as f64)).sqrt();
        }
        if pmm != 0. && pmm.abs() < down {
            pmm *= up;
            emm -= STEP;
        }
        let (mut p0, mut p1, mut e) = (0f64, pmm, emm); // P(n-1), P(n), scaled by 2^-e
        let mut scale = 2f64.powi(e);
        for n in m..=nmax {
            if n > m {
                let k = idx(n, m);
                let p2 = rec.a[k] * c * p1 - rec.b[k] * p0;
                p0 = p1;
                p1 = p2;
                if p1.abs() > BIG.sqrt() {
                    p0 *= down;
                    p1 *= down;
                    e += STEP;
                    scale = 2f64.powi(e);
                }
            }
            if e < -900 || q[n] == 0. {
                continue;
            }
            let k = idx(n, m);
            let p = p1 * scale;
            let dp = (n as f64 * c * p - rec.f[k] * p0 * scale) / s;
            let nf = n as f64;
            for (j, coef) in [model.c[k], model.s[k]].into_iter().enumerate() {
                let w = q[n] * coef;
                out.s1[j][m] += w * p;
                out.s2[j][m] += w * (nf + 1.) * p;
                out.s3[j][m] += w * nf * (nf + 1.) * p;
                out.d1[j][m] += w * dp;
            }
        }
    }
    out
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: grail-gradient-tiles SHA_TAB OUT_DIR [--level L] [--nmin N] [--taper N1:N2] [--radius KM] [--threads N] [--anomaly]");
    let opt = |k: &str| a.iter().position(|v| v == k).map(|i| a[i + 1].clone());
    let level: u32 = opt("--level").map(|v| v.parse()).transpose()?.unwrap_or(4);
    let nmin: usize = opt("--nmin").map(|v| v.parse()).transpose()?.unwrap_or(6);
    let (n1, n2): (usize, usize) = match opt("--taper") {
        Some(v) => {
            let (x, y) = v.split_once(':').context("--taper N1:N2")?;
            (x.parse()?, y.parse()?)
        }
        None => (650, 670),
    };
    ensure!(n2 > n1, "taper end must exceed its start");
    let threads: usize = opt("--threads").map(|v| v.parse()).transpose()?.unwrap_or(8);
    let anomaly = a.iter().any(|v| v == "--anomaly");
    let component: Option<usize> = match opt("--component").as_deref() {
        None => None,
        Some(c) => Some(["xx", "yy", "xy", "v", "vr"].iter().position(|k| *k == c).with_context(|| format!("--component {c}"))?),
    };
    let rotate = match opt("--frame").as_deref() {
        None | Some("me") => true,
        Some("pa") => false,
        Some(f) => bail!("--frame {f}: expected pa or me"),
    };
    let nmax = n2 - 1;
    let model = read_sha(&a[1], nmax)?;
    let radius = opt("--radius").map(|v| v.parse()).transpose()?.unwrap_or(model.r0);
    let out = Path::new(&a[2]);
    std::fs::create_dir_all(out)?;

    let (w, h) = ((2usize << level) * T, (1usize << level) * T);
    ensure!(w > 2 * nmax, "grid of {w} longitudes cannot carry degree {nmax}");
    let wts = weights(nmax, nmin, n1, n2);
    // q[n] carries GM/r^3 (R0/r)^n, so second derivatives of V come out in s^-2.
    let q: Vec<f64> = (0..=nmax).map(|n| wts[n] * model.gm / radius.powi(3) * (model.r0 / radius).powi(n as i32)).collect();
    let rec = recursion(nmax);
    if rotate {
        let m = me_to_pa();
        eprintln!("ME->PA rotation rows {:?}", m);
    }
    eprintln!("R0 {} km, GM {} km^3/s^2, degrees {nmin}..{n2} (taper from {n1}), r = {radius} km, grid {w} x {h}", model.r0, model.gm);

    let dlat = PI / h as f64;
    let lon0 = -PI + PI / w as f64;
    let fft = FftPlanner::<f64>::new().plan_fft_inverse(w);
    let mut field = vec![0f32; w * h];
    let chunk = h.div_ceil(threads);
    std::thread::scope(|sc| {
        for (k, part) in field.chunks_mut(chunk * w).enumerate() {
            let (model, rec, q, fft) = (&model, &rec, &q, &fft);
            sc.spawn(move || {
                let mut buf = vec![Complex64::new(0., 0.); w];
                let mut comps = vec![vec![0f64; w]; 5];
                for (jj, line) in part.chunks_mut(w).enumerate() {
                    let j = k * chunk + jj;
                    let t = (j as f64 + 0.5) * dlat; // colatitude of the pixel centre
                    let (st, cot) = (t.sin(), t.cos() / t.sin());
                    let sm = sums(t, model, rec, q);
                    // Per-order cosine and sine amplitudes of each synthesised component.
                    let ncomp = if anomaly { 1 } else if component.is_some() { 5 } else { 3 };
                    for (ci, comp) in comps.iter_mut().enumerate().take(ncomp) {
                        buf.iter_mut().for_each(|v| *v = Complex64::new(0., 0.));
                        for m in 0..=model.nmax {
                            let mf = m as f64;
                            let m2 = mf * mf / (st * st);
                            let part = |j: usize| -> f64 {
                                match (anomaly, ci) {
                                    // g_r = sum (n+1) GM/r^2 (R0/r)^n Y = r * s2
                                    (true, _) => radius * sm.s2[j][m],
                                    (false, 0) => -sm.s2[j][m] - cot * sm.d1[j][m] - sm.s3[j][m] + m2 * sm.s1[j][m],
                                    (false, 1) => -sm.s2[j][m] + cot * sm.d1[j][m] - m2 * sm.s1[j][m],
                                    (false, 2) => mf / st * (sm.d1[j][m] - cot * sm.s1[j][m]),
                                    (false, 3) => radius * radius * sm.s1[j][m],
                                    _ => -sm.s2[j][m],
                                }
                            };
                            // Vxy is in quadrature: d/dlon of (A cos + B sin) is m(-A sin + B cos).
                            let (ac, bs) = if !anomaly && ci == 2 { (part(1), -part(0)) } else { (part(0), part(1)) };
                            buf[m] = Complex64::new(ac, -bs) * Complex64::from_polar(1., mf * lon0);
                        }
                        fft.process(&mut buf);
                        for (o, v) in comp.iter_mut().zip(&buf) {
                            *o = v.re;
                        }
                    }
                    for (i, v) in line.iter_mut().enumerate() {
                        *v = if let Some(c) = component {
                            comps[c][i] as f32
                        } else if anomaly {
                            (comps[0][i] * 1e8) as f32 // km/s^2 -> mGal
                        } else {
                            let (xx, yy, xy) = (comps[0][i], comps[1][i], comps[2][i]);
                            let mean = 0.5 * (xx + yy);
                            let rad = (0.25 * (xx - yy).powi(2) + xy * xy).sqrt();
                            let l = if (mean + rad).abs() >= (mean - rad).abs() { mean + rad } else { mean - rad };
                            (-l * 1e9) as f32 // mass excess positive, s^-2 -> E
                        };
                    }
                }
            });
        }
    });

    if let Some(img) = opt("--compare") {
        compare(&field, w, h, &img)?;
    }
    if rotate {
        field = pa_to_me(&field, w, h);
    }

    // Robust ranges for the encoding and the default display.
    let mut sorted: Vec<f32> = field.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(sorted.len() == field.len(), "non-finite values in the synthesised field");
    sorted.sort_by(f32::total_cmp);
    let pct = |p: f64| sorted[((p / 100. * (sorted.len() - 1) as f64).round()) as usize] as f64;
    let (p001, p999, p02, p98) = (pct(0.1), pct(99.9), pct(2.), pct(98.));
    let (unit, step) = if anomaly { ("mGal", 50.) } else { ("E", 10.) };
    let enc = (p001.abs().max(p999.abs()) / step).ceil() * step;
    let disp = (p02.abs().max(p98.abs()) / step * 2.).ceil() * step / 2.;
    eprintln!("range {:.1}..{:.1} {unit}; 0.1/99.9% {p001:.1}/{p999:.1}; 2/98% {p02:.1}/{p98:.1}; encoding +-{enc}, display +-{disp}", sorted[0], sorted[sorted.len() - 1]);

    // HDF5 product.
    let what = if anomaly { "radial Bouguer gravity anomaly" } else { "Bouguer gravity gradient, largest-magnitude horizontal eigenvalue, mass excess positive" };
    {
        let tmp = out.join("grail-gradient.h5.tmp");
        let f = hdf5::File::create(&tmp)?;
        f.new_dataset_builder()
            .with_data(&ndarray::Array2::from_shape_vec((h, w), field.clone())?)
            .create("value")?;
        let lat: Vec<f64> = (0..h).map(|j| 90. - (j as f64 + 0.5) * 180. / h as f64).collect();
        let lon: Vec<f64> = (0..w).map(|i| -180. + (i as f64 + 0.5) * 360. / w as f64).collect();
        lunar_sar::save_vec(&f, "latitude_deg", &lat)?;
        lunar_sar::save_vec(&f, "longitude_deg", &lon)?;
        lunar_sar::save_vec(&f, "degree_weight", &wts)?;
        lunar_sar::text(&f, "quantity", what)?;
        lunar_sar::text(&f, "unit", unit)?;
        lunar_sar::text(&f, "source", "GRAIL GRGM1200A Bouguer potential, PDS grail-l-lgrs-5-rdr-v1 gggrx_1200a_bouguer_sha.tab (Goossens et al. 2016)")?;
        lunar_sar::text(&f, "method", "direct spherical-harmonic synthesis at pixel centres; value = largest-magnitude eigenvalue of -[Vxx Vxy; Vxy Vyy] (Andrews-Hanna et al. 2013 style)")?;
        lunar_sar::text(&f, "grid", "pixel centres of a simple cylindrical display grid, row 0 at 90 N, column 0 at 180 W")?;
        lunar_sar::text(&f, "frame", if rotate { "mean Earth/polar axis (DE421 ME via NAIF MOON_ME_DE440_ME421), bilinear from the synthesised PA grid" } else { "DE430 principal axes (model frame)" })?;
        lunar_sar::text(&f, "evaluation_radius_km", &radius.to_string())?;
        lunar_sar::text(&f, "degrees", &format!("weight 0 below {nmin}, 1 to {n1}, raised cosine to 0 at {n2}"))?;
        lunar_sar::text(&f, "created_utc", &chrono::Utc::now().to_rfc3339())?;
        drop(f);
        std::fs::rename(&tmp, out.join("grail-gradient.h5"))?;
    }

    // Tile pyramid.
    let quant = |v: f32| -> u8 {
        if !v.is_finite() {
            return 0;
        }
        (1. + 254. * ((v as f64 + enc) / (2. * enc))).round().clamp(1., 255.) as u8
    };
    let mut lvl = field;
    let (mut lw, mut lh) = (w, h);
    let mut index = serde_json::Map::new();
    for z in (0..=level).rev() {
        let dir = out.join(z.to_string());
        std::fs::create_dir_all(&dir)?;
        let (nx, ny) = (lw / T, lh / T);
        let mut names = vec![];
        for x in 0..nx {
            for y in 0..ny {
                let mut tile = vec![0u8; T * T];
                for j in 0..T {
                    for i in 0..T {
                        tile[j * T + i] = quant(lvl[(y * T + j) * lw + x * T + i]);
                    }
                }
                std::fs::write(dir.join(format!("{x}_{y}.bin")), &tile)?;
                names.push(serde_json::Value::from(format!("{x}_{y}")));
            }
        }
        index.insert(z.to_string(), names.into());
        if z > 0 {
            let (w2, h2) = (lw / 2, lh / 2);
            let mut next = vec![0f32; w2 * h2];
            for j in 0..h2 {
                for i in 0..w2 {
                    next[j * w2 + i] = 0.25 * (lvl[2 * j * lw + 2 * i] + lvl[2 * j * lw + 2 * i + 1] + lvl[(2 * j + 1) * lw + 2 * i] + lvl[(2 * j + 1) * lw + 2 * i + 1]);
                }
            }
            lvl = next;
            (lw, lh) = (w2, h2);
        }
    }
    std::fs::write(out.join("index.json"), serde_json::to_vec(&index)?)?;
    let meta = serde_json::json!({
        "tile": T, "max_level": level, "db_lo": -enc, "db_hi": enc, "unit": unit,
        "display_lo": -disp, "display_hi": disp,
        "layout": format!("equirectangular; level z has 2^(z+1) x 2^z tiles; column 0 at 180 W, row 0 at 90 N; bytes 0 = no data, 1..255 linear from {} to {} {unit}: GRAIL GRGM1200A {what}, degrees {nmin}-{n2} (raised-cosine taper from {n1}), evaluated at r = {radius} km", -enc, enc),
    });
    std::fs::write(out.join("meta.json"), serde_json::to_vec_pretty(&meta)?)?;
    if sorted.is_empty() {
        bail!("empty field");
    }
    Ok(())
}

/// Frame rotation matrix [angle]_axis as in SPICE (rotates the coordinate frame by angle).
fn frame_rot(axis: usize, ang: f64) -> [[f64; 3]; 3] {
    let (c, s) = (ang.cos(), ang.sin());
    match axis {
        1 => [[1., 0., 0.], [0., c, s], [0., -s, c]],
        2 => [[c, 0., -s], [0., 1., 0.], [s, 0., c]],
        _ => [[c, s, 0.], [-s, c, 0.], [0., 0., 1.]],
    }
}

fn matmul(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            o[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum();
        }
    }
    o
}

/// Matrix taking ME vectors to PA vectors (v_PA = M v_ME), from the TK frame angles.
fn me_to_pa() -> [[f64; 3]; 3] {
    let as_rad = |x: f64| (x / 3600.).to_radians();
    matmul(&matmul(&frame_rot(3, as_rad(67.8526)), &frame_rot(2, as_rad(78.6944))), &frame_rot(1, as_rad(0.2785)))
}

/// Resample a PA-frame grid to the ME-frame pixel centres of the same layout (bilinear).
fn pa_to_me(f: &[f32], w: usize, h: usize) -> Vec<f32> {
    let m = me_to_pa();
    let mut out = vec![0f32; w * h];
    for j in 0..h {
        let lat = (90. - (j as f64 + 0.5) * 180. / h as f64).to_radians();
        for i in 0..w {
            let lon = (-180. + (i as f64 + 0.5) * 360. / w as f64).to_radians();
            let v = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            let p: Vec<f64> = (0..3).map(|r| (0..3).map(|k| m[r][k] * v[k]).sum()).collect();
            let (plon, plat) = (p[1].atan2(p[0]).to_degrees(), p[2].clamp(-1., 1.).asin().to_degrees());
            // Fractional pixel-centre coordinates on the PA grid.
            let x = (plon + 180.) * w as f64 / 360. - 0.5;
            let y = ((90. - plat) * h as f64 / 180. - 0.5).clamp(0., (h - 1) as f64);
            let (x0, y0) = (x.floor(), y.floor().min((h - 2) as f64));
            let (fx, fy) = (x - x0, y - y0);
            let xi = |k: f64| (k as i64).rem_euclid(w as i64) as usize;
            let (xa, xb, ya) = (xi(x0), xi(x0 + 1.), y0 as usize);
            let g = |yy: usize, xx: usize| f[yy * w + xx] as f64;
            let v = (1. - fy) * ((1. - fx) * g(ya, xa) + fx * g(ya, xb)) + fy * ((1. - fx) * g(ya + 1, xa) + fx * g(ya + 1, xb));
            out[j * w + i] = v as f32;
        }
    }
    out
}

/// Difference statistics against a PDS GRAIL map (float32 LSB, 0..360 E, 90 N first).
fn compare(f: &[f32], w: usize, h: usize, img: &str) -> Result<()> {
    let b = std::fs::read(img)?;
    ensure!(b.len() == w * h * 4, "{img}: {} bytes, expected {} for {w} x {h}", b.len(), w * h * 4);
    let (mut sd, mut sp, mut sm, mut spm, mut maxd) = (0f64, 0f64, 0f64, 0f64, 0f64);
    for j in 0..h {
        for i in 0..w {
            let k = (j * w + i) * 4;
            let p = f32::from_le_bytes([b[k], b[k + 1], b[k + 2], b[k + 3]]) as f64;
            let m = f[j * w + (i + w / 2) % w] as f64; // ours starts at 180 W
            sd += (m - p).powi(2);
            sp += p * p;
            sm += m * m;
            spm += p * m;
            maxd = maxd.max((m - p).abs());
        }
    }
    let n = (w * h) as f64;
    eprintln!("compare: rms(PDS) {:.3}, rms(ours) {:.3}, rms(diff) {:.4}, max |diff| {:.4}, correlation {:.8}", (sp / n).sqrt(), (sm / n).sqrt(), (sd / n).sqrt(), maxd, spm / (sp * sm).sqrt());
    Ok(())
}
