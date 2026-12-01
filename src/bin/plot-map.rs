//! Render a mosaic as the Moon seen from Earth (orthographic) or as a latitude-longitude map.
//!
//! plot-map ROOT MOSAIC_H5 OUTPUT [--pixel-km D] [--latlon] [--view LON LAT HALF_KM] [--lroc WAC_TIF]
//!          [--title T] [--no-heading]
//! --no-heading omits the title and subtitle (for figures captioned in a document).
//! --lroc (with --view) adds the LROC WAC global morphologic mosaic (100 m, June 2013) beside the
//! radar map in the same projection, each output pixel the mean of 5 x 5 bilinear samples.
//! The orthographic view is centred on the sub-radar point at the middle of the observation
//! (from the cached geometry), or with --view looks straight down on LON, LAT and shows
//! +-HALF_KM; each output pixel takes the nearest mosaic sample. Gray scale is
//! the 1-99 percent range of the visible map, black low and white high.
use anyhow::{ensure, Result};
use lunar_sar::*;
use memmap2::Mmap;
use rustplotlib::*;
use std::path::Path;

const WAC_WIDTH: usize = 109164;
const WAC_HEIGHT: usize = 54582;

/// Memory-mapped LROC WAC mosaic: uncompressed 8-bit BigTIFF, contiguous rows, simple
/// cylindrical on a 1737.4 km sphere, 100 m pixels from 180 W, 90 N.
struct Wac {
    m: Mmap,
    base: usize,
}

impl Wac {
    fn open(path: &str) -> Result<Self> {
        let m = unsafe { Mmap::map(&std::fs::File::open(path)?)? };
        let u16le = |o: usize| u16::from_le_bytes([m[o], m[o + 1]]);
        let u64le = |o: usize| u64::from_le_bytes(m[o..o + 8].try_into().unwrap());
        ensure!(&m[0..4] == b"II\x2b\x00", "not a little-endian BigTIFF");
        let ifd = u64le(8) as usize;
        let mut first = None;
        let (mut w, mut h, mut bits, mut comp) = (0, 0, 0, 0);
        for i in 0..u64le(ifd) as usize {
            let e = ifd + 8 + 20 * i;
            let val = u64le(e + 12);
            match u16le(e) {
                256 => w = val as u32 as usize,
                257 => h = val as u16 as usize,
                258 => bits = val as u16,
                259 => comp = val as u16,
                273 => first = Some(u64le(val as usize) as usize),
                _ => {}
            }
        }
        ensure!(w == WAC_WIDTH && h == WAC_HEIGHT && bits == 8 && comp == 1, "unexpected WAC mosaic layout");
        let base = first.ok_or_else(|| anyhow::anyhow!("no strip offsets"))?;
        ensure!(m.len() == base + WAC_WIDTH * WAC_HEIGHT, "strips are not contiguous rows");
        Ok(Self { m, base })
    }

    /// Bilinear sample at longitude/latitude in radians.
    fn sample(&self, lon: f64, lat: f64) -> f64 {
        const R_M: f64 = 1737400.;
        const X0: f64 = -5458203.0763469;
        const Y0: f64 = 2729101.53817345;
        let lon = (lon + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
        let c = (R_M * lon - X0) / 100. - 0.5;
        let r = ((Y0 - R_M * lat) / 100. - 0.5).clamp(0., (WAC_HEIGHT - 1) as f64 - 1e-9);
        let (c0, r0) = (c.floor(), r.floor());
        let (fc, fr) = (c - c0, r - r0);
        let wrap = |c: f64| (c as i64).rem_euclid(WAC_WIDTH as i64) as usize;
        let (ca, cb) = (wrap(c0), wrap(c0 + 1.));
        let (ra, rb) = (r0 as usize, (r0 as usize + 1).min(WAC_HEIGHT - 1));
        let px = |row: usize, col: usize| self.m[self.base + row * WAC_WIDTH + col] as f64;
        px(ra, ca) * (1. - fc) * (1. - fr) + px(ra, cb) * fc * (1. - fr) + px(rb, ca) * (1. - fc) * fr + px(rb, cb) * fc * fr
    }
}

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let latlon = a.iter().any(|v| v == "--latlon");
    let headed = !a.iter().any(|v| v == "--no-heading");
    a.retain(|v| v != "--latlon" && v != "--no-heading");
    let mut take = |flag: &str| -> Option<String> { a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap()) };
    let px: f64 = take("--pixel-km").map(|v| v.parse().unwrap()).unwrap_or(2.);
    let title = take("--title").unwrap_or_else(|| "The Moon at 440 MHz".into());
    let lroc = take("--lroc").map(|p| Wac::open(&p)).transpose()?;
    let view: Option<[f64; 3]> = a.iter().position(|v| v == "--view").map(|i| {
        let v: Vec<f64> = a.drain(i..i + 4).skip(1).map(|x| x.parse().unwrap()).collect();
        [v[0], v[1], v[2]]
    });
    ensure!(a.len() == 4, "usage: plot-map ROOT MOSAIC_H5 OUTPUT [--pixel-km D] [--latlon] [--view LON LAT HALF_KM] [--title T]");
    let h = hdf5::File::open(&a[2])?;
    let ds = h.dataset("power_db")?;
    let s = ds.shape();
    let (ny, nx) = (s[0], s[1]);
    let map: Vec<f32> = ds.read_raw()?;
    let lr = read_vec(&h, "lon_range_deg")?;
    let ppd = read_vec(&h, "pixels_per_degree")?[0];
    let sample = |lon: f64, lat: f64| -> f64 {
        let lon = (lon + 180.).rem_euclid(360.) - 180.;
        let (ix, iy) = (((lon - lr[0]) * ppd).floor(), ((90. - lat) * ppd).floor());
        if ix < 0. || iy < 0. || ix as usize >= nx || iy as usize >= ny {
            return f64::NAN;
        }
        map[iy as usize * nx + ix as usize] as f64
    };
    let mut optical: Option<Vec<f64>> = None;
    let (xe, ye, vals, xl, yl, sub) = if latlon {
        let step = (px / (R * std::f64::consts::PI / 180.)).max(1. / ppd);
        let (nxo, nyo) = (((lr[1] - lr[0]) / step) as usize, (180. / step) as usize);
        let xe: Vec<f64> = (0..=nxo).map(|i| lr[0] + i as f64 * step).collect();
        let ye: Vec<f64> = (0..=nyo).map(|j| -90. + j as f64 * step).collect();
        let mut v = vec![f64::NAN; nxo * nyo];
        for j in 0..nyo {
            for i in 0..nxo {
                v[j * nxo + i] = sample(xe[i] + 0.5 * step, ye[j] + 0.5 * step);
            }
        }
        (xe, ye, v, "Longitude (degrees east)", "Latitude (degrees)", "simple cylindrical".to_string())
    } else {
        let o = match view {
            Some(v) => {
                let (lo, la) = (v[0].to_radians(), v[1].to_radians());
                [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
            }
            None => {
                let g = hdf5::File::open(Path::new(&a[1]).join("sector-states.h5"))?;
                let mids: Vec<Frame> = read_vec(&g, "mid_frames")?.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
                let v = mids[mids.len() / 2].view();
                let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                v.map(|x| x / n)
            }
        };
        let (lon0, lat0) = (o[1].atan2(o[0]), o[2].asin());
        // At the poles east is undefined; use the 0-degree meridian's east.
        let ex = if lat0.cos() < 1e-9 { [0., 1., 0.] } else { [-lon0.sin(), lon0.cos(), 0.] };
        let ey = [o[1] * ex[2] - o[2] * ex[1], o[2] * ex[0] - o[0] * ex[2], o[0] * ex[1] - o[1] * ex[0]];
        let extent = view.map(|v| v[2]).unwrap_or(R);
        let m = (extent / px).ceil() as usize + if view.is_some() { 0 } else { 2 };
        let xe: Vec<f64> = (0..=2 * m).map(|i| (i as f64 - m as f64) * px).collect();
        let mut vals = vec![f64::NAN; 4 * m * m];
        if let Some(wac) = &lroc {
            const SUB: usize = 5;
            let mut v = vec![f64::NAN; 4 * m * m];
            for j in 0..2 * m {
                for i in 0..2 * m {
                    let mut acc = 0.;
                    for sj in 0..SUB {
                        for si in 0..SUB {
                            let x = xe[i] + px * (si as f64 + 0.5) / SUB as f64;
                            let y = xe[j] + px * (sj as f64 + 0.5) / SUB as f64;
                            let z = (R * R - x * x - y * y).max(0.).sqrt();
                            let p: Vec<f64> = (0..3).map(|k| z * o[k] + x * ex[k] + y * ey[k]).collect();
                            acc += wac.sample(p[1].atan2(p[0]), (p[2] / R).clamp(-1., 1.).asin());
                        }
                    }
                    v[j * 2 * m + i] = acc / (SUB * SUB) as f64;
                }
            }
            optical = Some(v);
        }
        for j in 0..2 * m {
            for i in 0..2 * m {
                let (x, y) = (xe[i] + 0.5 * px, xe[j] + 0.5 * px);
                let r2 = x * x + y * y;
                if r2 >= R * R {
                    continue;
                }
                let z = (R * R - r2).sqrt();
                let p: Vec<f64> = (0..3).map(|k| z * o[k] + x * ex[k] + y * ey[k]).collect();
                vals[j * 2 * m + i] = sample(p[1].atan2(p[0]).to_degrees(), (p[2] / R).asin().to_degrees());
            }
        }
        (
            xe.clone(),
            xe,
            vals,
            if view.is_some() { "East (km)" } else { "Sky-plane east (km)" },
            if view.is_some() { "North (km)" } else { "Sky-plane north (km)" },
            {
                let (la, lo) = (lat0.to_degrees(), (lon0.to_degrees() + 180.).rem_euclid(360.) - 180.);
                let place = format!("{:.1}° {}, {:.1}° {}", la.abs(), if la < 0. { "S" } else { "N" }, lo.abs(), if lo < 0. { "W" } else { "E" });
                if view.is_some() { format!("orthographic view centred on {place}") } else { format!("orthographic view from the radar, sub-radar point {place}") }
            },
        )
    };
    let mut fin: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(!fin.is_empty(), "no mapped pixels");
    fin.sort_by(f64::total_cmp);
    let (lo, hi) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100]);
    let med = fin[fin.len() / 2];
    let shown: Vec<f64> = vals.iter().map(|v| if v.is_finite() { (v.clamp(lo, hi)) - med } else { lo - med }).collect();
    let pair = optical.is_some();
    let top = if headed { 22. } else { 6. };
    let (w, hgt) = if latlon { (240., 160.) } else if pair { (360., 215.) } else { (200., 215.) };
    let hgt = hgt - (22. - top);
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = w;
    fig.height_mm = hgt;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([xe[0], xe[xe.len() - 1]], [ye[0], ye[ye.len() - 1]], xl, yl);
    if latlon {
        ax.xticks = (-4..=4).map(|i| i as f64 * 30.).filter(|v| *v >= lr[0] && *v <= lr[1]).collect();
        ax.yticks = (-3..=3).map(|i| i as f64 * 30.).collect();
    } else {
        let ext = view.map(|v| v[2]).unwrap_or(1500.);
        let st = [25., 50., 100., 200., 250., 500.].into_iter().find(|s| 2. * ext / s <= 8.).unwrap_or(1000.);
        let k = (ext / st).floor() as i32;
        ax.xticks = (-k..=k).map(|i| i as f64 * st).collect();
        ax.yticks = ax.xticks.clone();
    }
    let (pw, ph) = if latlon { (200., 100.) } else { (160., 160.) };
    let mut p = Panel::new(Rect::new(24., top, pw, ph), ax.clone());
    p.push(Layer::Pcolormesh(Field::new(xe.clone(), ye.clone(), shown, sc)?));
    fig.panels.push(p);
    if let Some(v) = &optical {
        let mut f: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
        f.sort_by(f64::total_cmp);
        let (olo, ohi) = (f[f.len() / 100], f[f.len() * 99 / 100]);
        let so = fig.scale(Scale::new([olo, ohi], Normalization::Linear, power_colormap())?);
        let mut ax2 = ax.clone();
        ax2.ylabel = String::new();
        let x2 = 24. + pw + 12.;
        let mut q = Panel::new(Rect::new(x2, top, pw, ph), ax2);
        q.push(Layer::Pcolormesh(Field::new(xe.clone(), ye.clone(), v.iter().map(|x| x.clamp(olo, ohi)).collect(), so)?));
        fig.panels.push(q);
        let st = [5., 10., 20., 25., 50.].into_iter().find(|s| (ohi - olo) / s <= 7.).unwrap_or(100.);
        let t: Vec<f64> = ((olo / st).ceil() as i32..=(ohi / st).floor() as i32).map(|i| i as f64 * st).collect();
        let mut b2 = Colorbar::new(Rect::new(x2, top + ph + 16., pw, 2.5), so, "LROC WAC morphologic mosaic (8-bit number)".to_string(), t);
        b2.horizontal = true;
        fig.colorbars.push(b2);
    }
    let ticks: Vec<f64> = {
        let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 7.).unwrap_or(20.);
        (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect()
    };
    let mut bar = Colorbar::new(Rect::new(24., top + ph + 16., pw, 2.5), sc, "Power relative to the map median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let what = if pair { "left: focused delay-Doppler patches on LOLA LDEM\\_64, 27 November 2026; right: LROC WAC 100 m mosaic" } else { "Focused delay-Doppler patches on LOLA LDEM\\_64, 27 November 2026" };
    if headed {
        fig.heading(title, Some(&format!("{what}; {sub}")))?;
    }
    fig.save(&a[3])?;
    Ok(())
}
