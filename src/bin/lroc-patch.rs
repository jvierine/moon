//! Resample the LROC WAC global morphologic mosaic onto a patch's east/north cell grid.
//!
//! lroc-patch WAC_TIF PATCH_H5 OUT_H5 [--sub N]
//! The mosaic is an uncompressed 8-bit BigTIFF, one row per strip, simple cylindrical on a
//! 1737.4 km sphere, 100 m pixels, starting at 180 W, 90 N (pixel-is-area). Each output cell
//! averages N x N bilinear samples at the cell's sub-grid points, mapped to longitude and
//! latitude with the same azimuthal-equidistant patch geometry as the radar products.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use memmap2::Mmap;
use std::fs::File;

const R_M: f64 = 1737400.;
const WIDTH: usize = 109164;
const HEIGHT: usize = 54582;
const PIXEL_M: f64 = 100.;
const X0: f64 = -5458203.0763469;
const Y0: f64 = 2729101.53817345;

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

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: lroc-patch WAC_TIF PATCH_H5 OUT_H5 [--sub N]");
    let sub: usize = a.iter().position(|v| v == "--sub").map(|i| a[i + 1].parse()).transpose()?.unwrap_or(5);
    let file = File::open(&a[1])?;
    let m = unsafe { Mmap::map(&file)? };
    let base = data_offset(&m)?;
    let px = |row: usize, col: usize| m[base + row * WIDTH + col] as f64;
    // Bilinear sample at longitude/latitude (radians), longitude wrapping.
    let sample = |lon: f64, lat: f64| -> f64 {
        let lon = (lon + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        let c = (R_M * lon - X0) / PIXEL_M - 0.5;
        let r = ((Y0 - R_M * lat) / PIXEL_M - 0.5).clamp(0., (HEIGHT - 1) as f64 - 1e-9);
        let (c0, r0) = (c.floor(), r.floor());
        let (fc, fr) = (c - c0, r - r0);
        let wrap = |c: f64| (c as i64).rem_euclid(WIDTH as i64) as usize;
        let (ca, cb) = (wrap(c0), wrap(c0 + 1.));
        let (ra, rb) = (r0 as usize, (r0 as usize + 1).min(HEIGHT - 1));
        px(ra, ca) * (1. - fc) * (1. - fr) + px(ra, cb) * fc * (1. - fr) + px(rb, ca) * (1. - fc) * fr + px(rb, cb) * fc * fr
    };
    let h = hdf5::File::open(&a[2])?;
    let east = read_vec(&h, "east_km")?;
    let north = read_vec(&h, "north_km")?;
    let centre = read_vec(&h, "centre_lon_lat_deg")?;
    let (lon0, lat0) = (centre[0].to_radians(), centre[1].to_radians());
    let up = [lat0.cos() * lon0.cos(), lat0.cos() * lon0.sin(), lat0.sin()];
    let eb = [-lon0.sin(), lon0.cos(), 0.];
    let nb = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
    let cell = east[1] - east[0];
    let r_km = R_M / 1e3;
    let mut out = vec![0.; north.len() * east.len()];
    for (j, &y0) in north.iter().enumerate() {
        for (i, &x0) in east.iter().enumerate() {
            let mut acc = 0.;
            for sj in 0..sub {
                for si in 0..sub {
                    let x = x0 + cell * ((si as f64 + 0.5) / sub as f64 - 0.5);
                    let y = y0 + cell * ((sj as f64 + 0.5) / sub as f64 - 0.5);
                    let rad = x.hypot(y);
                    let th = rad / r_km;
                    let sc = if rad > 0. { th.sin() / rad } else { 1. / r_km };
                    let p: Vec<f64> = (0..3).map(|k| th.cos() * up[k] + sc * (x * eb[k] + y * nb[k])).collect();
                    let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                    acc += sample(p[1].atan2(p[0]), (p[2] / n).asin());
                }
            }
            out[j * east.len() + i] = acc / (sub * sub) as f64;
        }
    }
    let f = hdf5::File::create(&a[3])?;
    f.new_dataset::<f64>().shape((north.len(), east.len())).create("lroc_wac")?.write_raw(&out)?;
    save_vec(&f, "east_km", &east)?;
    save_vec(&f, "north_km", &north)?;
    save_vec(&f, "centre_lon_lat_deg", &centre)?;
    text(&f, "source", "LROC WAC global morphologic mosaic, 100 m per pixel (June 2013), 8-bit DN, cell means of bilinear samples")?;
    Ok(())
}
