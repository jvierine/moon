//! Choose ionospheric-calibration sites: flat terrain with sharp small craters, well clear of the
//! Doppler equator for the whole night, at moderate incidence.
//!
//! select-sites ROOT WAC_TIF OUT_DIR [--spacing KM] [--half-km H] [--min-mu MU]
//!     [--min-equator-km D] [--max-relief-m M] [--count N] [--separation-km S] [--chunk K]
//! Candidates lie on an equal-area tiling of the sphere (rows of constant latitude SPACING km
//! apart, default 50 km, centres SPACING km apart along each row). A candidate is kept when, over
//! the whole night (geometry blocks of ROOT):
//!   * its incidence cosine is at least MU (default 0.35), and
//!   * its distance from the Doppler-equator plane, R |x . w(t)| with w the unit apparent rotation
//!     axis, stays at least D km (default 350) for every point of the square patch of half-width
//!     H km (default 15) about it;
//! and its terrain over the patch is flat: the rms of LOLA heights (LOLA_DEM_DIR) about a fitted
//! plane, sampled every 500 m, is at most M metres (default 250). Survivors are ranked by crater
//! sharpness, the rms of the LROC WAC high-pass (sampled every 100 m, minus its 1 km Gaussian
//! smoothing) divided by the mean DN, and taken greedily, at least S km apart (default 150), up to N
//! sites (default 60). OUT_DIR receives all.h5 (lon_deg, lat_deg, index, min_incidence_cos,
//! min_equator_km, relief_m, crater_contrast) and chunk-*.h5 lists of at most K (default 24)
//! centres for batch imaging, the format of make-centres.
use anyhow::{ensure, Result};
use lunar_sar::{save_vec, terrain::Terrain, text, Experiment};
use memmap2::Mmap;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

#[path = "hemi_support/geom.rs"]
#[allow(dead_code)]
mod geom;

const R: f64 = 1737.4;
static PASS_EQ: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
const WIDTH: usize = 109164;
const HEIGHT: usize = 54582;
const PIXEL_M: f64 = 100.;
const X0: f64 = -5458203.0763469;
const Y0: f64 = 2729101.53817345;

fn data_offset(m: &[u8]) -> Result<usize> {
    let u16le = |o: usize| u16::from_le_bytes([m[o], m[o + 1]]);
    let u64le = |o: usize| u64::from_le_bytes(m[o..o + 8].try_into().unwrap());
    ensure!(&m[0..4] == b"II\x2b\x00", "not a little-endian BigTIFF");
    let ifd = u64le(8) as usize;
    let n = u64le(ifd) as usize;
    let mut first = None;
    for i in 0..n {
        let e = ifd + 8 + 20 * i;
        if u16le(e) == 273 {
            first = Some(u64le(u64le(e + 12) as usize) as usize);
        }
    }
    let first = first.ok_or_else(|| anyhow::anyhow!("no strip offsets"))?;
    ensure!(m.len() == first + WIDTH * HEIGHT, "unexpected WAC mosaic layout");
    Ok(first)
}

/// Point of the sphere at (east, north) km from the centre (azimuthal equidistant, as the patches).
fn patch_point(lon0: f64, lat0: f64, x: f64, y: f64) -> [f64; 3] {
    let up = [lat0.cos() * lon0.cos(), lat0.cos() * lon0.sin(), lat0.sin()];
    let eb = [-lon0.sin(), lon0.cos(), 0.];
    let nb = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
    let rad = x.hypot(y);
    let th = rad / R;
    let sc = if rad > 0. { th.sin() / rad } else { 1. / R };
    [0, 1, 2].map(|k| th.cos() * up[k] + sc * (x * eb[k] + y * nb[k]))
}

fn blur(x: &[f64], n: usize, sigma: f64) -> Vec<f64> {
    let r = (3. * sigma).ceil() as i64;
    let k: Vec<f64> = (-r..=r).map(|i| (-(i * i) as f64 / (2. * sigma * sigma)).exp()).collect();
    let pass = |src: &[f64], along_x: bool| -> Vec<f64> {
        let mut out = vec![0.; n * n];
        for j in 0..n {
            for i in 0..n {
                let (mut s, mut w) = (0., 0.);
                for (q, kq) in k.iter().enumerate() {
                    let d = q as i64 - r;
                    let (ii, jj) = if along_x { (i as i64 + d, j as i64) } else { (i as i64, j as i64 + d) };
                    if ii >= 0 && jj >= 0 && (ii as usize) < n && (jj as usize) < n {
                        s += kq * src[jj as usize * n + ii as usize];
                        w += kq;
                    }
                }
                out[j * n + i] = s / w;
            }
        }
        out
    };
    pass(&pass(x, true), false)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: select-sites ROOT WAC_TIF OUT_DIR [--spacing KM] [--half-km H] [--min-mu MU] [--min-equator-km D] [--max-relief-m M] [--count N] [--separation-km S] [--chunk K]");
    let opt = |k: &str, d: f64| -> Result<f64> { Ok(a.iter().position(|s| s == k).map(|i| a[i + 1].parse()).transpose()?.unwrap_or(d)) };
    let (spacing, half, min_mu, min_eq) = (opt("--spacing", 50.)?, opt("--half-km", 15.)?, opt("--min-mu", 0.35)?, opt("--min-equator-km", 350.)?);
    let (max_relief, count, sep, chunk) = (opt("--max-relief-m", 250.)?, opt("--count", 60.)? as usize, opt("--separation-km", 150.)?, opt("--chunk", 24.)? as usize);
    let root = Path::new(&a[1]);
    let exp = Experiment::open(root)?;
    frame::set_ipp(exp.ipp_s);
    let g = hdf5::File::open(root.join("sector-states.h5"))?;
    let mids: Vec<Frame> = lunar_sar::read_vec(&g, "mid_frames")?.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
    let view = geom::View::open(root.join("sector-states.h5").to_str().unwrap())?;
    let span = view.u.len() as f64 * 600.;
    // Apparent rotation axis every 300 s between the first and last block midpoints, each oriented
    // like the mid-night axis (the extrapolated ends of the night are not used).
    let wmid = view.axis(0.5 * span);
    let axes: Vec<[f64; 3]> = (0..=((span - 600.) / 300.) as usize)
        .map(|k| {
            let w = view.axis(300. + k as f64 * 300.);
            let s = if w.iter().zip(&wmid).map(|(a, b)| a * b).sum::<f64>() < 0. { -1. } else { 1. };
            w.map(|v| s * v)
        })
        .collect();
    let turn = axes.iter().map(|w| w.iter().zip(&wmid).map(|(a, b)| a * b).sum::<f64>().clamp(-1., 1.).acos().to_degrees()).fold(0., f64::max);
    println!("apparent rotation axis: mid {wmid:.3?}, largest departure {turn:.2} degrees");
    let dem = std::env::var_os("LOLA_DEM_DIR").ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required"))?;
    let terrain = Terrain::open(Path::new(&dem))?;
    let file = std::fs::File::open(&a[2])?;
    let m = unsafe { Mmap::map(&file)? };
    let base = data_offset(&m)?;
    let wac = |p: [f64; 3]| -> f64 {
        let (lon, lat) = (p[1].atan2(p[0]), p[2].clamp(-1., 1.).asin());
        let c = ((R * 1e3 * lon - X0) / PIXEL_M - 0.5).round() as i64;
        let r = (((Y0 - R * 1e3 * lat) / PIXEL_M - 0.5).round() as i64).clamp(0, HEIGHT as i64 - 1) as usize;
        m[base + r * WIDTH + c.rem_euclid(WIDTH as i64) as usize] as f64
    };
    // Equal-area candidate tiling.
    let mut cand = Vec::new();
    let dlat = (spacing / R).to_degrees();
    let rows = (180. / dlat).floor() as i64;
    for r in 0..=rows {
        let lat = -90. + (r as f64 + 0.5) * 180. / (rows + 1) as f64;
        let n = (std::f64::consts::TAU * R * lat.to_radians().cos() / spacing).ceil().max(1.) as usize;
        for c in 0..n {
            cand.push((-180. + (c as f64 + 0.5) * 360. / n as f64, lat));
        }
    }
    {
        let (lo, la) = (cand[cand.len() / 2].0.to_radians(), cand[cand.len() / 2].1.to_radians());
        let x0 = [R * la.cos() * lo.cos(), R * la.cos() * lo.sin(), R * la.sin()];
        let mu_all: Vec<f64> = cand
            .iter()
            .map(|&(lon, lat)| {
                let (lo, la) = (lon.to_radians(), lat.to_radians());
                let x = [R * la.cos() * lo.cos(), R * la.cos() * lo.sin(), R * la.sin()];
                mids.iter().map(|f| f.incidence_cos(x)).fold(f64::MAX, f64::min)
            })
            .collect();
        let pass = mu_all.iter().filter(|&&v| v >= min_mu).count();
        println!("{} geometry blocks; {pass} candidates with incidence cosine >= {min_mu} all night (example {:?} mu {:.3})", mids.len(), x0, mids[0].incidence_cos(x0));
    }
    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8);
    let scored: Vec<Option<[f64; 6]>> = std::thread::scope(|s| {
        let hs: Vec<_> = cand
            .chunks(cand.len().div_ceil(threads))
            .map(|ch| {
                let (mids, axes, terrain, wac) = (&mids, &axes, &terrain, &wac);
                s.spawn(move || {
                    ch.iter()
                        .map(|&(lon, lat)| -> Option<[f64; 6]> {
                            let (lo, la) = (lon.to_radians(), lat.to_radians());
                            let x0 = [R * la.cos() * lo.cos(), R * la.cos() * lo.sin(), R * la.sin()];
                            let mu = mids.iter().map(|f| f.incidence_cos(x0)).fold(f64::MAX, f64::min);
                            if mu < min_mu {
                                return None;
                            }
                            let corners = [(-half, -half), (-half, half), (half, -half), (half, half), (0., 0.)];
                            let eq = corners
                                .iter()
                                .map(|&(x, y)| {
                                    let p = patch_point(lo, la, x, y);
                                    let side = axes[0].iter().zip(&p).map(|(w, q)| w * q).sum::<f64>().signum();
                                    // Clearance is lost if the point changes side during the night.
                                    axes.iter().map(|w| side * R * w.iter().zip(&p).map(|(wk, q)| wk * q).sum::<f64>()).fold(f64::MAX, f64::min)
                                })
                                .fold(f64::MAX, f64::min);
                            if eq < min_eq {
                                return None;
                            }
                            PASS_EQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            // Relief about a plane from LOLA, every 500 m.
                            let nd = (2. * half / 0.5) as usize + 1;
                            let mut rows = Vec::with_capacity(nd * nd);
                            for j in 0..nd {
                                for i in 0..nd {
                                    let (x, y) = (-half + 0.5 * i as f64, -half + 0.5 * j as f64);
                                    let p = patch_point(lo, la, x, y);
                                    let q = terrain.point(p.map(|v| v * R));
                                    rows.push((x, y, ((q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt() - R) * 1e3));
                                }
                            }
                            let relief = plane_rms(&rows);
                            if PASS_EQ.load(std::sync::atomic::Ordering::Relaxed) == 1 {
                                println!("example relief {relief:.1} m, first height {:.1} m", rows[0].2);
                            }
                            if !(relief <= max_relief) {
                                return None;
                            }
                            // Crater sharpness from WAC, every 100 m.
                            let nw = (2. * half / 0.1) as usize;
                            let img: Vec<f64> = (0..nw * nw).map(|k| wac(patch_point(lo, la, -half + 0.1 * ((k % nw) as f64 + 0.5), -half + 0.1 * ((k / nw) as f64 + 0.5)))).collect();
                            let low = blur(&img, nw, 10.);
                            let mean = img.iter().sum::<f64>() / img.len() as f64;
                            let hp = (img.iter().zip(&low).map(|(v, l)| (v - l).powi(2)).sum::<f64>() / img.len() as f64).sqrt();
                            if mean <= 1. {
                                return None;
                            }
                            Some([lon, lat, mu, eq, relief, hp / mean])
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let mut ok: Vec<[f64; 6]> = scored.into_iter().flatten().collect();
    println!("{} pass incidence and Doppler-equator cuts", PASS_EQ.load(std::sync::atomic::Ordering::Relaxed));
    println!("{} candidates, {} pass incidence, Doppler-equator and relief cuts", cand.len(), ok.len());
    ok.sort_by(|x, y| y[5].total_cmp(&x[5]));
    let unit = |v: &[f64; 6]| {
        let (lo, la) = (v[0].to_radians(), v[1].to_radians());
        [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
    };
    let mut chosen: Vec<[f64; 6]> = Vec::new();
    for v in &ok {
        let p = unit(v);
        if chosen.iter().all(|c| {
            let q = unit(c);
            R * (p[0] * q[0] + p[1] * q[1] + p[2] * q[2]).clamp(-1., 1.).acos() >= sep
        }) {
            chosen.push(*v);
            if chosen.len() == count {
                break;
            }
        }
    }
    println!("{} sites chosen", chosen.len());
    for (k, v) in chosen.iter().enumerate() {
        println!("{k:3} lon {:+8.2} lat {:+7.2}  mu {:.2}  equator {:5.0} km  relief {:4.0} m  crater contrast {:.3}", v[0], v[1], v[2], v[3], v[4], v[5]);
    }
    let out = Path::new(&a[3]);
    std::fs::create_dir_all(out)?;
    let write = |path: &Path, list: &[(usize, [f64; 6])]| -> Result<()> {
        let f = hdf5::File::create(path)?;
        save_vec(&f, "lon_deg", &list.iter().map(|v| v.1[0]).collect::<Vec<_>>())?;
        save_vec(&f, "lat_deg", &list.iter().map(|v| v.1[1]).collect::<Vec<_>>())?;
        save_vec(&f, "index", &list.iter().map(|v| v.0 as f64).collect::<Vec<_>>())?;
        save_vec(&f, "min_incidence_cos", &list.iter().map(|v| v.1[2]).collect::<Vec<_>>())?;
        save_vec(&f, "min_equator_km", &list.iter().map(|v| v.1[3]).collect::<Vec<_>>())?;
        save_vec(&f, "relief_m", &list.iter().map(|v| v.1[4]).collect::<Vec<_>>())?;
        save_vec(&f, "crater_contrast", &list.iter().map(|v| v.1[5]).collect::<Vec<_>>())?;
        text(&f, "selection", &format!("Equal-area candidates every {spacing} km; incidence cosine >= {min_mu} all night; every corner of the {half} km half-width patch >= {min_eq} km from the Doppler-equator plane all night; LOLA relief about a plane <= {max_relief} m; ranked by LROC WAC 1 km high-pass rms over mean DN; >= {sep} km apart; at most {count} sites."))?;
        Ok(())
    };
    let list: Vec<(usize, [f64; 6])> = chosen.into_iter().enumerate().collect();
    write(&out.join("all.h5"), &list)?;
    for (k, ch) in list.chunks(chunk).enumerate() {
        write(&out.join(format!("chunk-{k}.h5")), ch)?;
    }
    Ok(())
}

/// Rms of heights about the least-squares plane h = a + b x + c y.
fn plane_rms(rows: &[(f64, f64, f64)]) -> f64 {
    let mut m = [[0.; 4]; 3];
    for &(x, y, h) in rows {
        let v = [1., x, y];
        for i in 0..3 {
            for j in 0..3 {
                m[i][j] += v[i] * v[j];
            }
            m[i][3] += v[i] * h;
        }
    }
    for c in 0..3 {
        let p = (c..3).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs())).unwrap();
        m.swap(c, p);
        for r in 0..3 {
            if r != c {
                let f = m[r][c] / m[c][c];
                for j in c..4 {
                    m[r][j] -= f * m[c][j];
                }
            }
        }
    }
    let p: Vec<f64> = (0..3).map(|i| m[i][3] / m[i][i]).collect();
    (rows.iter().map(|&(x, y, h)| (h - p[0] - p[1] * x - p[2] * y).powi(2)).sum::<f64>() / rows.len() as f64).sqrt()
}
