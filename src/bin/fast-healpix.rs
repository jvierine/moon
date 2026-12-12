//! Native-resolution equal-area mosaic of focused patch products on a HEALPix grid.
//!
//! fast-healpix build OUT_H5 NSIDE OC_DIR [SC_DIR] [--gain TABLE PREFIX] [--threads N] [--weight-power P]
//! fast-healpix view HEALPIX_H5 OUT_H5 LON0 LAT0 HALF_KM PIXEL_KM [--sub K]
//!
//! build: the map is the HEALPix RING pixelisation of the 1737.4 km sphere in the MOON_ME frame
//! (pixel direction = body-fixed unit vector; longitude east, z = sin latitude), 12 NSIDE^2 pixels of
//! equal area, so the sampling density is the same everywhere on the sphere (NSIDE 8192: 0.217 km
//! pixels, finer than the 0.25 km patch cells). No latitude-longitude or projected intermediate grid
//! is used: every pixel centre falling inside a patch is mapped to its azimuthal-equidistant offset
//! from the patch centre and samples the native patch grid bilinearly. As in fast-mosaic, each patch
//! contributes the mean of its looks (normalized_look_power) times its focused k-space support
//! density (delay gradient times mean cross-range Doppler rate), times the gain-table multiplier
//! (antenna gains, law, dwell calibration), and patches are blended in linear power with weight
//! cos^2(pi x / 2h) cos^2(pi y / 2h) times the received-power scale (inverse multiplier) raised to P
//! (default 1; P = 2 is the inverse-variance weight when receiver noise dominates, so a patch seen
//! 10 dB lower in a dwell's beam counts 100 times less).
//! Patches absent from the gain table are skipped. Pixels of a patch are found by stepping its
//! native grid at a fifth of a HEALPix pixel and collecting the distinct pixels hit. Writes the
//! covered pixels only: pixel (u32 RING index), oc_power, oc_weight and, with SC_DIR, sc_power,
//! sc_weight (NaN where a channel has no data), plus nside.
//!
//! view: an equal-area (Lambert azimuthal) display raster of a HEALPix mosaic for figures, in the
//! fast-mosaic layout (oc_power, sc_power, cpr, half_width_km, pixel_km, centre_lon_lat_deg), so
//! `fast-mosaic render` draws it. Each display pixel averages the linear powers of K x K sub-samples,
//! each taking the HEALPix pixel containing it (K defaults to the display/HEALPix pixel ratio + 1).
use anyhow::{ensure, Result};
use lunar_sar::healpix::{npix, pix2vec, vec2pix};
use lunar_sar::{read_vec, save_vec, text};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;

const R: f64 = 1737.4;

struct Basis {
    c: [f64; 3],
    e: [f64; 3],
    n: [f64; 3],
}

fn basis(lon: f64, lat: f64) -> Basis {
    let (lo, la) = (lon.to_radians(), lat.to_radians());
    Basis {
        c: [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
        e: [-lo.sin(), lo.cos(), 0.],
        n: [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Unit vector at azimuthal-equidistant offset (ex, ny) km from the basis centre.
fn offset_to_vec(b: &Basis, ex: f64, ny: f64) -> [f64; 3] {
    let rho = (ex * ex + ny * ny).sqrt();
    if rho < 1e-12 {
        return b.c;
    }
    let th = rho / R;
    let (s, c) = th.sin_cos();
    [0, 1, 2].map(|k| c * b.c[k] + s * (ex / rho * b.e[k] + ny / rho * b.n[k]))
}

/// Azimuthal-equidistant offset (km) of unit vector q from the basis centre (None beyond 90 deg).
fn vec_to_offset(b: &Basis, q: [f64; 3]) -> Option<(f64, f64)> {
    let ct = dot(q, b.c).clamp(-1., 1.);
    if ct <= 0. {
        return None;
    }
    let th = ct.acos();
    let scl = if th > 1e-12 { R * th / th.sin() } else { R };
    Some((scl * dot(q, b.e), scl * dot(q, b.n)))
}

type Gain = (HashMap<String, f64>, String);

fn read_gain(path: &str, prefix: &str) -> Result<Gain> {
    let h = hdf5::File::open(path)?;
    let keys: Vec<hdf5::types::FixedAscii<16>> = h.dataset("key")?.read_raw()?;
    let m = read_vec(&h, "multiplier_db")?;
    let map = keys.iter().map(|k| k.as_str().to_string()).zip(m).collect();
    Ok((map, if prefix == "-" { String::new() } else { prefix.to_string() }))
}

/// Weighted samples (pixel, taper * wgain * value, taper * wgain) of one patch.
fn patch_samples(f: &Path, nside: u64, gain: Option<&Gain>, wpow: f64) -> Result<Option<Vec<(u32, f32, f32)>>> {
    let (mult, wgain) = match gain {
        Some((table, prefix)) => {
            let stem = f.file_stem().unwrap().to_string_lossy();
            let key = stem.trim_start_matches("patch-");
            let full = if prefix.is_empty() { key.to_string() } else { format!("{prefix}-{key}") };
            match table.get(&full) {
                Some(m) => (10f64.powf(m / 10.), 10f64.powf(-wpow * m / 10.)),
                None => return Ok(None),
            }
        }
        None => (1., 1.),
    };
    let h = hdf5::File::open(f)?;
    let c = read_vec(&h, "centre_lon_lat_deg")?;
    let east = read_vec(&h, "east_km")?;
    let ds = h.dataset("normalized_look_power")?;
    let shape = ds.shape();
    let (nl, m) = (shape[0], shape[1]);
    let raw: Vec<f64> = ds.read_raw()?;
    let gr = read_vec(&h, "range_delay_s_per_km")?;
    let dr = read_vec(&h, "doppler_rate_rad_per_km_s")?;
    let density = gr[0].abs() * dr.iter().map(|v| v.abs()).sum::<f64>() / dr.len() as f64;
    let mut mean = vec![f64::NAN; m * m];
    for (k, out) in mean.iter_mut().enumerate() {
        let (mut s, mut cnt) = (0., 0);
        for l in 0..nl {
            let v = raw[l * m * m + k];
            if v.is_finite() {
                s += v;
                cnt += 1;
            }
        }
        if cnt == nl {
            *out = s / cnt as f64 * density * mult;
        }
    }
    let b = basis(c[0], c[1]);
    let dx = east[1] - east[0];
    let hw = 0.5 * (east[m - 1] - east[0]) + 0.5 * dx;
    // Distinct HEALPix pixels over the patch square: step at a fifth of a pixel.
    let pix_km = (4. * std::f64::consts::PI * R * R / npix(nside) as f64).sqrt();
    let step = pix_km / 5.;
    let ns = (2. * hw / step).ceil() as usize;
    let mut pix: Vec<u32> = Vec::with_capacity(ns * ns / 20);
    let mut last = u32::MAX;
    for j in 0..=ns {
        let ny = -hw + 2. * hw * j as f64 / ns as f64;
        for i in 0..=ns {
            let ex = -hw + 2. * hw * i as f64 / ns as f64;
            let p = vec2pix(nside, offset_to_vec(&b, ex, ny)) as u32;
            if p != last {
                pix.push(p);
                last = p;
            }
        }
    }
    pix.sort_unstable();
    pix.dedup();
    let mut out = Vec::with_capacity(pix.len());
    for p in pix {
        let Some((ex, ny)) = vec_to_offset(&b, pix2vec(nside, p as u64)) else { continue };
        if ex.abs() >= hw || ny.abs() >= hw {
            continue;
        }
        let (fx, fy) = ((ex - east[0]) / dx, (ny - east[0]) / dx);
        if fx < 0. || fy < 0. || fx >= (m - 1) as f64 || fy >= (m - 1) as f64 {
            continue;
        }
        let (i0, j0) = (fx as usize, fy as usize);
        let (tx, ty) = (fx - i0 as f64, fy - j0 as f64);
        let (mut v, mut wv) = (0., 0.);
        for (dj, wy) in [(0, 1. - ty), (1, ty)] {
            for (di, wx) in [(0, 1. - tx), (1, tx)] {
                let s = mean[(j0 + dj) * m + i0 + di];
                if s.is_finite() {
                    v += wx * wy * s;
                    wv += wx * wy;
                }
            }
        }
        if wv < 0.5 {
            continue;
        }
        let taper = (std::f64::consts::FRAC_PI_2 * ex / hw).cos().powi(2) * (std::f64::consts::FRAC_PI_2 * ny / hw).cos().powi(2);
        out.push((p, (taper * wgain * v / wv) as f32, (taper * wgain) as f32));
    }
    Ok(Some(out))
}

/// Blend one directory of patches into dense HEALPix sums (value, weight); returns patches used.
fn accumulate(dir: &Path, nside: u64, gain: Option<&Gain>, wpow: f64, threads: usize, sum: &mut [f32], wsum: &mut [f32]) -> Result<usize> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.file_name().is_some_and(|f| f.to_string_lossy().starts_with("patch-")) && p.extension().is_some_and(|e| e == "h5"))
        .collect();
    files.sort();
    let next = AtomicUsize::new(0);
    let (tx, rx) = sync_channel::<Result<Option<Vec<(u32, f32, f32)>>>>(4 * threads);
    let mut used = 0;
    std::thread::scope(|s| -> Result<()> {
        for _ in 0..threads {
            let tx = tx.clone();
            let (files, next) = (&files, &next);
            s.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= files.len() {
                    break;
                }
                if tx.send(patch_samples(&files[i], nside, gain, wpow)).is_err() {
                    break;
                }
            });
        }
        drop(tx);
        for (k, r) in rx.iter().enumerate() {
            if let Some(v) = r? {
                used += 1;
                for (p, a, w) in v {
                    sum[p as usize] += a;
                    wsum[p as usize] += w;
                }
            }
            if (k + 1) % 2000 == 0 {
                eprintln!("  {} / {} patches", k + 1, files.len());
            }
        }
        Ok(())
    })?;
    Ok(used)
}

fn build(a: &[String], gain: Option<&Gain>, gain_path: Option<&str>, threads: usize, wpow: f64) -> Result<()> {
    ensure!(a.len() >= 5, "usage: fast-healpix build OUT_H5 NSIDE OC_DIR [SC_DIR] [--gain TABLE PREFIX] [--threads N]");
    let nside: u64 = a[3].parse()?;
    ensure!(npix(nside) < u32::MAX as u64, "NSIDE too large for u32 pixel indices");
    let np = npix(nside) as usize;
    let mut os = vec![0f32; np];
    let mut ow = vec![0f32; np];
    let nu = accumulate(Path::new(&a[4]), nside, gain, wpow, threads, &mut os, &mut ow)?;
    println!("OC: {nu} patches");
    let (mut ss, mut sw) = (Vec::new(), Vec::new());
    if a.len() > 5 {
        ss = vec![0f32; np];
        sw = vec![0f32; np];
        let n2 = accumulate(Path::new(&a[5]), nside, gain, wpow, threads, &mut ss, &mut sw)?;
        println!("SC: {n2} patches");
    }
    let has_sc = !ss.is_empty();
    let covered: Vec<u32> = (0..np).filter(|&p| ow[p] > 1e-12 || (has_sc && sw[p] > 1e-12)).map(|p| p as u32).collect();
    let val = |s: &[f32], w: &[f32]| -> Vec<f32> { covered.iter().map(|&p| if w[p as usize] > 1e-12 { s[p as usize] / w[p as usize] } else { f32::NAN }).collect() };
    let f = hdf5::File::create(&a[2])?;
    f.new_dataset_builder().with_data(&covered).create("pixel")?;
    f.new_dataset_builder().with_data(&val(&os, &ow)).create("oc_power")?;
    f.new_dataset_builder().with_data(&covered.iter().map(|&p| ow[p as usize]).collect::<Vec<f32>>()).create("oc_weight")?;
    if has_sc {
        f.new_dataset_builder().with_data(&val(&ss, &sw)).create("sc_power")?;
        f.new_dataset_builder().with_data(&covered.iter().map(|&p| sw[p as usize]).collect::<Vec<f32>>()).create("sc_weight")?;
    }
    save_vec(&f, "nside", &[nside as f64])?;
    let pix_km = (4. * std::f64::consts::PI * R * R / npix(nside) as f64).sqrt();
    save_vec(&f, "pixel_size_km", &[pix_km])?;
    text(&f, "layout", "HEALPix RING scheme (Gorski et al. 2005) on the 1737.4 km sphere in MOON_ME; pixel direction is the body-fixed unit vector (longitude east, z = sin latitude). Only covered pixels are stored (pixel = RING index). Equal-area pixels of side sqrt(4 pi R^2 / 12 nside^2); this is the sampling grid, not the physical resolution.")?;
    text(&f, "values", "Support-density-weighted look means in receiver-noise units times the gain-table multiplier, blended in linear power over patches with cos^2 taper times received-power weight; NaN where a channel has no data.")?;
    if let Some(g) = gain_path {
        text(&f, "gain_table", g)?;
    }
    save_vec(&f, "weight_power", &[wpow])?;
    println!("{} covered pixels of {} ({:.3} km)", covered.len(), np, pix_km);
    Ok(())
}

fn view(a: &[String], sub: Option<usize>) -> Result<()> {
    ensure!(a.len() >= 8, "usage: fast-healpix view HEALPIX_H5 OUT_H5 LON0 LAT0 HALF_KM PIXEL_KM [--sub K]");
    let h = hdf5::File::open(&a[2])?;
    let nside = read_vec(&h, "nside")?[0] as u64;
    let pix: Vec<u32> = h.dataset("pixel")?.read_raw()?;
    let np = npix(nside) as usize;
    let dense = |name: &str| -> Result<Option<Vec<f32>>> {
        let Ok(d) = h.dataset(name) else { return Ok(None) };
        let v: Vec<f32> = d.read_raw()?;
        let mut m = vec![f32::NAN; np];
        for (p, x) in pix.iter().zip(v) {
            m[*p as usize] = x;
        }
        Ok(Some(m))
    };
    let oc = dense("oc_power")?.unwrap();
    let sc = dense("sc_power")?;
    let (lon0, lat0, half, px): (f64, f64, f64, f64) = (a[4].parse()?, a[5].parse()?, a[6].parse()?, a[7].parse()?);
    let pix_km = read_vec(&h, "pixel_size_km")?[0];
    let k = sub.unwrap_or((px / pix_km).ceil() as usize + 1).max(1);
    let n = (2. * half / px).round() as usize;
    let g = basis(lon0, lat0);
    let mut o = vec![f32::NAN; n * n];
    let mut s = vec![f32::NAN; n * n];
    for iy in 0..n {
        for ix in 0..n {
            let (mut so, mut co, mut ssc, mut cs) = (0f64, 0, 0f64, 0);
            for sy in 0..k {
                let y = -half + (iy as f64 + (sy as f64 + 0.5) / k as f64) * px;
                for sx in 0..k {
                    let x = -half + (ix as f64 + (sx as f64 + 0.5) / k as f64) * px;
                    let rho = (x * x + y * y).sqrt();
                    if rho >= 2. * R {
                        continue;
                    }
                    // Inverse Lambert azimuthal equal-area.
                    let cc = 2. * (rho / (2. * R)).asin();
                    let (ux, uy) = if rho > 1e-12 { (x / rho, y / rho) } else { (0., 0.) };
                    let q = [0, 1, 2].map(|m| cc.cos() * g.c[m] + cc.sin() * (ux * g.e[m] + uy * g.n[m]));
                    let p = vec2pix(nside, q) as usize;
                    if oc[p].is_finite() {
                        so += oc[p] as f64;
                        co += 1;
                    }
                    if let Some(sc) = &sc {
                        if sc[p].is_finite() {
                            ssc += sc[p] as f64;
                            cs += 1;
                        }
                    }
                }
            }
            // Require most sub-samples to hold data, so coverage edges are not biased.
            if co * 2 > k * k {
                o[iy * n + ix] = (so / co as f64) as f32;
            }
            if cs * 2 > k * k {
                s[iy * n + ix] = (ssc / cs as f64) as f32;
            }
        }
    }
    let f = hdf5::File::create(&a[3])?;
    f.new_dataset::<f32>().shape((n, n)).create("oc_power")?.write_raw(&o)?;
    if sc.is_some() {
        f.new_dataset::<f32>().shape((n, n)).create("sc_power")?.write_raw(&s)?;
        let cpr: Vec<f32> = s.iter().zip(&o).map(|(s, o)| if s.is_finite() && o.is_finite() && *o > 0. { s / o } else { f32::NAN }).collect();
        f.new_dataset::<f32>().shape((n, n)).create("cpr")?.write_raw(&cpr)?;
    }
    save_vec(&f, "centre_lon_lat_deg", &[lon0, lat0])?;
    save_vec(&f, "half_width_km", &[half])?;
    save_vec(&f, "pixel_km", &[px])?;
    text(&f, "layout", "Display raster of a HEALPix mosaic: Lambert azimuthal equal-area on the 1737.4 km sphere centred at centre_lon_lat_deg; row j, column i at x = -half + (i + 0.5) pixel, y = -half + (j + 0.5) pixel. Each pixel averages K x K sub-samples of the HEALPix pixels in linear power.")?;
    text(&f, "source", &a[2])?;
    println!("view {n} x {n} at {px} km, {k} x {k} sub-samples");
    Ok(())
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let gain_arg = a.iter().position(|v| v == "--gain").map(|i| a.drain(i..i + 3).skip(1).collect::<Vec<_>>());
    let threads = a.iter().position(|v| v == "--threads").map(|i| a.drain(i..i + 2).nth(1).unwrap().parse::<usize>().unwrap());
    let wpow = a.iter().position(|v| v == "--weight-power").map(|i| a.drain(i..i + 2).nth(1).unwrap().parse::<f64>().unwrap()).unwrap_or(1.);
    let sub = a.iter().position(|v| v == "--sub").map(|i| a.drain(i..i + 2).nth(1).unwrap().parse::<usize>().unwrap());
    match a.get(1).map(String::as_str) {
        Some("build") => {
            let gain = match &gain_arg { Some(v) => Some(read_gain(&v[0], &v[1])?), None => None };
            let t = threads.unwrap_or_else(|| std::thread::available_parallelism().map_or(4, |n| n.get()));
            build(&a, gain.as_ref(), gain_arg.as_ref().map(|v| v[0].as_str()), t, wpow)
        }
        Some("view") => view(&a, sub),
        _ => anyhow::bail!("usage: fast-healpix build|view ..."),
    }
}
