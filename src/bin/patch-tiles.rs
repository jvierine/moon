//! Cut the globe viewer's tile pyramid directly from 125 m patch products, without an
//! intermediate latitude-longitude mosaic.
//!
//! patch-tiles PATCH_DIR OUT_DIR [--max-level 8] [--db-range -8 12]
//! Tiles follow map-tiles: level z has 2^(z+1) x 2^z tiles of 180 x 180 pixels (column 0 at
//! 180 W, row 0 at 90 N); level 8 has 256 pixels per degree (about 118 m at the equator). Every
//! finest-level pixel samples, bilinearly, each patch (patch-NNNNN.h5, normalized_look_power with
//! one plane, e.g. the filtered look means) whose square covers it, at the pixel's
//! azimuthal-equidistant offset from the patch centre on the 1737.4 km sphere, and the patches are
//! blended in dB with weight cos^2(pi x / 2h) cos^2(pi y / 2h), as in the mosaic. Each patch is
//! first multiplied by its focused k-space support density (mean over looks of the delay gradient
//! times the cross-range Doppler rate at the patch centre), the mosaic's area correction.
//! Coarser levels average the dB of their valid children. Bytes: 0 = no data, 1..255 linear in dB
//! relative to the median of all patch cells. Writes OUT_DIR/Z/X_Y.bin, meta.json and index.json.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::collections::HashMap;
use std::io::Write;

const T: usize = 180;
const R: f64 = 1737.4;

struct P {
    n: usize,
    east0: f64,
    d: f64,
    half: f64,
    up: [f64; 3],
    eb: [f64; 3],
    nb: [f64; 3],
    db: Vec<f32>,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let zmax = take("--max-level", 1).map(|v| v[0] as u32).unwrap_or(8);
    let range = take("--db-range", 2).unwrap_or(vec![-8., 12.]);
    ensure!(a.len() == 3, "usage: patch-tiles PATCH_DIR OUT_DIR [--max-level Z] [--db-range LO HI]");
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.file_name().is_some_and(|n| n.to_string_lossy().starts_with("patch-") && n.to_string_lossy().ends_with(".h5"))).collect();
    files.sort();
    let mut patches: Vec<P> = Vec::new();
    let mut sample: Vec<f32> = Vec::new();
    for (q, path) in files.iter().enumerate() {
        let Ok(h) = hdf5::File::open(path) else { continue };
        let Ok(ds) = h.dataset("normalized_look_power") else { continue };
        let n = ds.shape()[1];
        let p: Vec<f32> = ds.read_raw::<f32>()?;
        let g = read_vec(&h, "range_delay_s_per_km")?;
        let dr = read_vec(&h, "doppler_rate_rad_per_km_s")?;
        let dens = g.iter().zip(&dr).map(|(g, d)| 1e9 * (g * d).abs()).sum::<f64>() / g.len() as f64;
        let east = read_vec(&h, "east_km")?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let (lo, la) = (c[0].to_radians(), c[1].to_radians());
        let db: Vec<f32> = p[..n * n].iter().map(|v| if v.is_finite() && *v > 0. { (10. * (*v as f64 * dens).log10()) as f32 } else { f32::NAN }).collect();
        sample.extend(db.iter().step_by(17).copied().filter(|v| v.is_finite()));
        patches.push(P {
            n,
            east0: east[0],
            d: east[1] - east[0],
            half: -east[0] + 0.5 * (east[1] - east[0]),
            up: [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
            eb: [-lo.sin(), lo.cos(), 0.],
            nb: [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
            db,
        });
        if q % 200 == 0 {
            eprintln!("read {} / {}", q + 1, files.len());
        }
    }
    sample.sort_by(f32::total_cmp);
    let median = sample[sample.len() / 2] as f64;
    drop(sample);
    println!("{} patches, median {median:.2} dB", patches.len());
    // Finest level, tile by tile, in parallel.
    let (ntx, nty) = (2usize << zmax, 1usize << zmax);
    let step = 360. / (ntx * T) as f64;
    let reach = (std::f64::consts::SQRT_2 * patches[0].half / R) + std::f64::consts::SQRT_2 * (T as f64 * step).to_radians();
    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8);
    let keys: Vec<(usize, usize)> = (0..nty).flat_map(|y| (0..ntx).map(move |x| (x, y))).collect();
    let chunk = keys.len().div_ceil(threads);
    let pr = &patches;
    let finest: HashMap<(usize, usize), Vec<f32>> = std::thread::scope(|s| {
        let hs: Vec<_> = keys
            .chunks(chunk)
            .map(|ks| {
                s.spawn(move || {
                    let mut out = HashMap::new();
                    for &(tx, ty) in ks {
                        let (clon, clat) = ((-180. + (tx as f64 + 0.5) * T as f64 * step).to_radians(), (90. - (ty as f64 + 0.5) * T as f64 * step).to_radians());
                        let cu = [clat.cos() * clon.cos(), clat.cos() * clon.sin(), clat.sin()];
                        let cand: Vec<&P> = pr.iter().filter(|p| dot(p.up, cu).clamp(-1., 1.).acos() < reach).collect();
                        if cand.is_empty() {
                            continue;
                        }
                        let mut buf = vec![f32::NAN; T * T];
                        let mut any = false;
                        for j in 0..T {
                            let lat = (90. - ((ty * T + j) as f64 + 0.5) * step).to_radians();
                            for i in 0..T {
                                let lon = (-180. + ((tx * T + i) as f64 + 0.5) * step).to_radians();
                                let q = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                                let (mut sw, mut sv) = (0f64, 0f64);
                                for p in &cand {
                                    let cth = dot(q, p.up).clamp(-1., 1.);
                                    if cth <= 0. {
                                        continue;
                                    }
                                    let th = cth.acos();
                                    let sc = if th > 1e-12 { R * th / th.sin() } else { R };
                                    let (x, y) = (sc * dot(q, p.eb), sc * dot(q, p.nb));
                                    if x.abs() >= p.half || y.abs() >= p.half {
                                        continue;
                                    }
                                    let (fx, fy) = ((x - p.east0) / p.d, (y - p.east0) / p.d);
                                    if fx < 0. || fy < 0. || fx >= (p.n - 1) as f64 || fy >= (p.n - 1) as f64 {
                                        continue;
                                    }
                                    let (i0, j0) = (fx as usize, fy as usize);
                                    let (ux, uy) = (fx - i0 as f64, fy - j0 as f64);
                                    let (mut s, mut ws) = (0f64, 0f64);
                                    for (dj, wy) in [(0, 1. - uy), (1, uy)] {
                                        for (di, wx) in [(0, 1. - ux), (1, ux)] {
                                            let v = p.db[(j0 + dj) * p.n + i0 + di];
                                            if v.is_finite() {
                                                s += wx * wy * v as f64;
                                                ws += wx * wy;
                                            }
                                        }
                                    }
                                    if ws < 0.5 {
                                        continue;
                                    }
                                    let hp = std::f64::consts::FRAC_PI_2 / p.half;
                                    let w = ((hp * x).cos() * (hp * y).cos()).powi(2);
                                    sv += w * s / ws;
                                    sw += w;
                                }
                                if sw > 0. {
                                    buf[j * T + i] = (sv / sw - median) as f32;
                                    any = true;
                                }
                            }
                        }
                        if any {
                            out.insert((tx, ty), buf);
                        }
                    }
                    out
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    println!("level {zmax}: {} tiles", finest.len());
    let out = std::path::Path::new(&a[2]);
    let encode = |v: &[f32]| -> Vec<u8> { v.iter().map(|x| if x.is_finite() { (1. + 254. * (*x as f64 - range[0]) / (range[1] - range[0])).round().clamp(1., 255.) as u8 } else { 0 }).collect() };
    let mut level = finest;
    let mut index: Vec<(u32, Vec<String>)> = Vec::new();
    let mut written = 0;
    for z in (0..=zmax).rev() {
        let dir = out.join(z.to_string());
        std::fs::create_dir_all(&dir)?;
        let mut names = Vec::new();
        let mut keys: Vec<&(usize, usize)> = level.keys().collect();
        keys.sort();
        for &(tx, ty) in keys {
            std::fs::write(dir.join(format!("{tx}_{ty}.bin")), encode(&level[&(tx, ty)]))?;
            names.push(format!("\"{tx}_{ty}\""));
            written += 1;
        }
        index.push((z, names));
        if z == 0 {
            break;
        }
        // Next coarser level: mean of valid children in dB.
        let mut coarse: HashMap<(usize, usize), Vec<f32>> = HashMap::new();
        for (&(tx, ty), buf) in &level {
            let c = coarse.entry((tx / 2, ty / 2)).or_insert_with(|| vec![0f32; 2 * T * T]);
            let (ox, oy) = ((tx % 2) * T / 2, (ty % 2) * T / 2);
            for j in 0..T {
                for i in 0..T {
                    let v = buf[j * T + i];
                    if v.is_finite() {
                        let k = (oy + j / 2) * T + ox + i / 2;
                        c[k] += v;
                        c[T * T + k] += 1.;
                    }
                }
            }
        }
        level = coarse
            .into_iter()
            .map(|(k, c)| (k, (0..T * T).map(|q| if c[T * T + q] > 0. { c[q] / c[T * T + q] } else { f32::NAN }).collect()))
            .collect();
    }
    let mut f = std::fs::File::create(out.join("meta.json"))?;
    write!(
        f,
        "{{\"tile\":{T},\"max_level\":{zmax},\"db_lo\":{},\"db_hi\":{},\"median_db\":{median},\"layout\":\"equirectangular; level z has 2^(z+1) x 2^z tiles; column 0 at 180 W, row 0 at 90 N; bytes 0 = no data, 1..255 linear in dB relative to the map median\"}}",
        range[0], range[1]
    )?;
    let body: Vec<String> = index.iter().map(|(z, n)| format!("\"{z}\":[{}]", n.join(","))).collect();
    std::fs::write(out.join("index.json"), format!("{{{}}}", body.join(",")))?;
    println!("{written} tiles written, levels 0..{zmax}, median {median:.2} dB");
    Ok(())
}
