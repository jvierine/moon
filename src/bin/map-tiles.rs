//! Cut a mosaic into a global equirectangular tile pyramid for the globe viewer.
//!
//! map-tiles MOSAIC_H5 OUT_DIR [--max-level Z] [--db-range LO HI]
//! Level z covers the sphere with 2^(z+1) x 2^z tiles of 180 x 180 pixels (column 0 starts at
//! 180 W, row 0 at 90 N); the finest level (default 6) has 64 pixels per degree. Each tile is
//! raw unsigned bytes, row-major: 0 = no data, 1..255 = power in dB relative to the map median,
//! linear from LO to HI (default -8 to +12 dB). Finest-level pixels take the mosaic sample at
//! their centre; coarser levels average the dB of their valid children. Only tiles holding data
//! are written, as OUT_DIR/Z/X_Y.bin, with OUT_DIR/meta.json describing the encoding and
//! OUT_DIR/index.json listing the written tiles per level ("X_Y" names).
//! --linear NAME reads the dataset NAME as linear power (e.g. reflectivity from global-invert)
//! instead of power_db; non-positive values are empty.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::io::Write;

const T: usize = 180;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let zmax = take("--max-level", 1).map(|v| v[0] as u32).unwrap_or(6);
    let range = take("--db-range", 2).unwrap_or(vec![-8., 12.]);
    let linear = a.iter().position(|v| v == "--linear").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    ensure!(a.len() == 3, "usage: map-tiles MOSAIC_H5 OUT_DIR [--max-level Z] [--db-range LO HI]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset(linear.as_deref().unwrap_or("power_db"))?;
    let s = ds.shape();
    let (ny, nx) = (s[0], s[1]);
    let mut map: Vec<f32> = ds.read_raw()?;
    if linear.is_some() {
        for v in map.iter_mut() {
            *v = if v.is_finite() && *v > 0. { 10. * v.log10() } else { f32::NAN };
        }
    }
    let lr = read_vec(&h, "lon_range_deg").unwrap_or(vec![-180., 180.]);
    // Equal-area HEALPix RING input (healpix_nside present): every tile pixel takes the value of
    // the HEALPix pixel containing its centre (display only; the tiles are the viewer's format).
    let nside: Option<u64> = read_vec(&h, "healpix_nside").ok().map(|v| v[0] as u64);
    // Sample an equal-area cropped mosaic directly into display tiles.
    let laea = if h.link_exists("x0_km") && h.link_exists("y0_km") {
        let origin = read_vec(&h, "centre_lon_lat_deg")?;
        let (l, b) = (origin[0].to_radians(), origin[1].to_radians());
        let spacing = read_vec(&h, "pixel_km")?[0];
        ensure!(spacing.is_finite() && spacing > 0.);
        Some((l, b.sin(), b.cos(), spacing, read_vec(&h, "x0_km")?[0], read_vec(&h, "y0_km")?[0]))
    } else { None };
    let ppd = read_vec(&h, "pixels_per_degree").map(|v| v[0]).unwrap_or(1.);
    let mut fin: Vec<f32> = map.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(!fin.is_empty(), "empty mosaic");
    fin.sort_by(f32::total_cmp);
    let median = fin[fin.len() / 2] as f64;
    drop(fin);
    // Finest level as dB relative to the median (NaN where empty).
    let (w, hgt) = ((T << (zmax + 1)) as usize, (T << zmax) as usize);
    let step = 360. / w as f64;
    let mut level: Vec<f32> = vec![f32::NAN; w * hgt];
    for j in 0..hgt {
        let lat = 90. - (j as f64 + 0.5) * step;
        let iy = ((90. - lat) * ppd).floor() as usize;
        if laea.is_none() && nside.is_none() && iy >= ny {
            continue;
        }
        for i in 0..w {
            let lon = -180. + (i as f64 + 0.5) * step;
            if let Some((l0, sb, cb, spacing, x0, y0)) = laea {
                let (s, c) = lat.to_radians().sin_cos();
                let (sd, cd) = (lon.to_radians() - l0).sin_cos();
                let dot = sb * s + cb * c * cd;
                if dot < 0. { continue; }
                let k = 1737.4 * (2. / (1. + dot)).sqrt();
                let x = ((k * c * sd - x0) / spacing).floor();
                let y = ((k * (cb * s - sb * c * cd) - y0) / spacing).floor();
                if x >= 0. && x < nx as f64 && y >= 0. && y < ny as f64 {
                    let v = map[y as usize * nx + x as usize];
                    if v.is_finite() { level[j * w + i] = (v as f64 - median) as f32; }
                }
                continue;
            }
            if let Some(ns) = nside {
                let v = map[lunar_sar::healpix::ang2pix(ns, lat.to_radians().sin(), lon.to_radians()) as usize];
                if v.is_finite() {
                    level[j * w + i] = (v as f64 - median) as f32;
                }
                continue;
            }
            let ix = ((lon - lr[0]) * ppd).floor();
            if ix < 0. || ix as usize >= nx {
                continue;
            }
            let v = map[iy * nx + ix as usize];
            if v.is_finite() {
                level[j * w + i] = (v as f64 - median) as f32;
            }
        }
    }
    drop(map);
    let out = std::path::Path::new(&a[2]);
    let (mut lw, mut lh) = (w, hgt);
    let mut written = 0;
    let mut index: Vec<(u32, Vec<String>)> = Vec::new();
    for z in (0..=zmax).rev() {
        let dir = out.join(z.to_string());
        std::fs::create_dir_all(&dir)?;
        let mut names = Vec::new();
        for ty in 0..lh / T {
            for tx in 0..lw / T {
                let mut buf = vec![0u8; T * T];
                let mut any = false;
                for j in 0..T {
                    for i in 0..T {
                        let v = level[(ty * T + j) * lw + tx * T + i];
                        if v.is_finite() {
                            let q = 1. + 254. * (v as f64 - range[0]) / (range[1] - range[0]);
                            buf[j * T + i] = q.round().clamp(1., 255.) as u8;
                            any = true;
                        }
                    }
                }
                if any {
                    std::fs::write(dir.join(format!("{tx}_{ty}.bin")), &buf)?;
                    names.push(format!("\"{tx}_{ty}\""));
                    written += 1;
                }
            }
        }
        index.push((z, names));
        if z == 0 {
            break;
        }
        // Next coarser level: mean of valid children in dB.
        let (cw, ch) = (lw / 2, lh / 2);
        let mut coarse = vec![f32::NAN; cw * ch];
        for j in 0..ch {
            for i in 0..cw {
                let (mut s, mut n) = (0f32, 0);
                for (dj, di) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                    let v = level[(2 * j + dj) * lw + 2 * i + di];
                    if v.is_finite() {
                        s += v;
                        n += 1;
                    }
                }
                if n > 0 {
                    coarse[j * cw + i] = s / n as f32;
                }
            }
        }
        level = coarse;
        lw = cw;
        lh = ch;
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
