//! Cut the LROC WAC global morphologic mosaic into the globe viewer's tile pyramid.
//!
//! lroc-tiles WAC_TIF RADAR_TILES_DIR OUT_DIR [--threads N]
//! Same layout as map-tiles: level z has 2^(z+1) x 2^z tiles of 180 x 180 pixels, column 0 at
//! 180 W, row 0 at 90 N, finest level 6 (64 pixels per degree, about 470 m at the equator).
//! A finest-level pixel is the mean of the 100 m mosaic pixels whose centres fall inside it
//! (about 4.7 x 4.7 of them, fewer in longitude towards the poles in metres but not in pixels,
//! since both grids are simple cylindrical); coarser pixels average their four children.
//! Bytes are the mosaic's 8-bit value clamped to 1..255 (0 = no data). Only the tiles listed in
//! RADAR_TILES_DIR/index.json are written, so the layer covers exactly the radar map.
use anyhow::{ensure, Result};
use memmap2::Mmap;
use std::{collections::HashMap, fs::File, path::Path};

const R_M: f64 = 1737400.;
const WIDTH: usize = 109164;
const HEIGHT: usize = 54582;
const PIXEL_M: f64 = 100.;
const X0: f64 = -5458203.0763469;
const Y0: f64 = 2729101.53817345;
const T: usize = 180;
const ZMAX: u32 = 6;

fn u16le(b: &[u8], o: usize) -> u16 {
    u16::from_le_bytes([b[o], b[o + 1]])
}
fn u64le(b: &[u8], o: usize) -> u64 {
    u64::from_le_bytes(b[o..o + 8].try_into().unwrap())
}

/// Validate the BigTIFF layout and return the first strip offset.
fn data_offset(m: &[u8]) -> Result<usize> {
    ensure!(&m[0..4] == b"II\x2b\x00", "not a little-endian BigTIFF");
    let ifd = u64le(m, 8) as usize;
    let n = u64le(m, ifd) as usize;
    let mut first = None;
    let (mut w, mut h, mut bits, mut comp) = (0, 0, 0, 0);
    for i in 0..n {
        let e = ifd + 8 + 20 * i;
        let tag = u16le(m, e);
        let val = u64le(m, e + 12);
        match tag {
            256 => w = val as u32 as usize,
            257 => h = val as u16 as usize,
            258 => bits = val as u16,
            259 => comp = val as u16,
            273 => first = Some(u64le(m, val as usize) as usize),
            _ => {}
        }
    }
    ensure!(w == WIDTH && h == HEIGHT && bits == 8 && comp == 1, "unexpected WAC mosaic layout");
    let first = first.ok_or_else(|| anyhow::anyhow!("no strip offsets"))?;
    ensure!(m.len() == first + WIDTH * HEIGHT, "strips are not contiguous rows");
    Ok(first)
}

/// Source index range [a, b) of pixel centres inside the edge interval [e0, e1) (pixel units).
fn centres(e0: f64, e1: f64) -> (i64, i64) {
    ((e0 - 0.5).ceil() as i64, (e1 - 0.5).ceil() as i64)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: lroc-tiles WAC_TIF RADAR_TILES_DIR OUT_DIR [--threads N]");
    let threads: usize = a.iter().position(|v| v == "--threads").map(|i| a[i + 1].parse()).transpose()?.unwrap_or(16);
    let file = File::open(&a[1])?;
    let m = unsafe { Mmap::map(&file)? };
    let base = data_offset(&m)?;
    let index: HashMap<String, Vec<String>> = serde_json::from_slice(&std::fs::read(Path::new(&a[2]).join("index.json"))?)?;
    let out = Path::new(&a[3]);

    // Finest level over the whole sphere.
    let (gw, gh) = ((2usize << ZMAX) * T, (1usize << ZMAX) * T);
    let ppd = gh as f64 / 180.;
    let deg_px = R_M * std::f64::consts::PI / 180. / PIXEL_M; // source pixels per degree
    let cols: Vec<(i64, i64)> = (0..gw)
        .map(|i| {
            let l0 = -180. + i as f64 / ppd;
            centres((R_M * l0.to_radians() - X0) / PIXEL_M, (R_M * (l0 + 1. / ppd).to_radians() - X0) / PIXEL_M)
        })
        .collect();
    let rows: Vec<(i64, i64)> = (0..gh)
        .map(|j| {
            let top = 90. - j as f64 / ppd;
            centres((Y0 - R_M * top.to_radians()) / PIXEL_M, (Y0 - R_M * (top - 1. / ppd).to_radians()) / PIXEL_M)
        })
        .collect();
    eprintln!("finest level {gw} x {gh}, {deg_px:.1} source pixels per degree");
    let mut fine = vec![0u8; gw * gh];
    let chunk = gh.div_ceil(threads);
    std::thread::scope(|s| {
        for (k, part) in fine.chunks_mut(chunk * gw).enumerate() {
            let (m, cols, rows) = (&m, &cols, &rows);
            s.spawn(move || {
                for (jj, line) in part.chunks_mut(gw).enumerate() {
                    let (r0, r1) = rows[k * chunk + jj];
                    let (r0, r1) = (r0.max(0) as usize, (r1.max(0) as usize).min(HEIGHT));
                    for (i, v) in line.iter_mut().enumerate() {
                        let (c0, c1) = cols[i];
                        let (mut sum, mut n) = (0u64, 0u64);
                        for r in r0..r1 {
                            let row = &m[base + r * WIDTH..base + (r + 1) * WIDTH];
                            for c in c0..c1 {
                                sum += row[c.rem_euclid(WIDTH as i64) as usize] as u64;
                                n += 1;
                            }
                        }
                        if n > 0 {
                            *v = ((sum as f64 / n as f64).round() as u64).clamp(1, 255) as u8;
                        }
                    }
                }
            });
        }
    });

    // Pyramid and output.
    let mut level = fine;
    let (mut w, mut h) = (gw, gh);
    let mut written = 0;
    for z in (0..=ZMAX).rev() {
        let dir = out.join(z.to_string());
        std::fs::create_dir_all(&dir)?;
        for name in index.get(&z.to_string()).into_iter().flatten() {
            let (x, y) = name.split_once('_').ok_or_else(|| anyhow::anyhow!("index name {name}"))?;
            let (x, y): (usize, usize) = (x.parse()?, y.parse()?);
            let mut tile = vec![0u8; T * T];
            for j in 0..T {
                tile[j * T..(j + 1) * T].copy_from_slice(&level[(y * T + j) * w + x * T..(y * T + j) * w + x * T + T]);
            }
            std::fs::write(dir.join(format!("{name}.bin")), &tile)?;
            written += 1;
        }
        if z > 0 {
            let (w2, h2) = (w / 2, h / 2);
            let mut next = vec![0u8; w2 * h2];
            for j in 0..h2 {
                for i in 0..w2 {
                    let q = [level[2 * j * w + 2 * i], level[2 * j * w + 2 * i + 1], level[(2 * j + 1) * w + 2 * i], level[(2 * j + 1) * w + 2 * i + 1]];
                    let (s, n) = q.iter().filter(|&&v| v > 0).fold((0u32, 0u32), |(s, n), &v| (s + v as u32, n + 1));
                    if n > 0 {
                        next[j * w2 + i] = ((s as f64 / n as f64).round() as u32).clamp(1, 255) as u8;
                    }
                }
            }
            level = next;
            (w, h) = (w2, h2);
        }
    }
    let _ = h;
    std::fs::copy(Path::new(&a[2]).join("index.json"), out.join("index.json"))?;
    std::fs::write(
        out.join("meta.json"),
        format!(
            "{{\"tile\":{T},\"max_level\":{ZMAX},\"db_lo\":0,\"db_hi\":254,\"unit\":\"DN\",\"display_lo\":20,\"display_hi\":170,\"layout\":\"equirectangular; level z has 2^(z+1) x 2^z tiles; column 0 at 180 W, row 0 at 90 N; bytes 0 = no data, 1..255 = LROC WAC global morphologic mosaic (June 2013, 100 m) 8-bit value, box-averaged\"}}"
        ),
    )?;
    println!("wrote {written} tiles to {}", out.display());
    Ok(())
}
