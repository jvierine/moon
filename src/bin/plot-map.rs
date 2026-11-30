//! Render a mosaic as the Moon seen from Earth (orthographic) or as a latitude-longitude map.
//!
//! plot-map ROOT MOSAIC_H5 OUTPUT [--pixel-km D] [--latlon] [--title T]
//! The orthographic view is centred on the sub-radar point at the middle of the observation
//! (from the cached geometry); each output pixel takes the nearest mosaic sample. Gray scale is
//! the 1-99 percent range of the visible map, black low and white high.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let latlon = a.iter().any(|v| v == "--latlon");
    a.retain(|v| v != "--latlon");
    let mut take = |flag: &str| -> Option<String> { a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap()) };
    let px: f64 = take("--pixel-km").map(|v| v.parse().unwrap()).unwrap_or(2.);
    let title = take("--title").unwrap_or_else(|| "The Moon at 440 MHz".into());
    ensure!(a.len() == 4, "usage: plot-map ROOT MOSAIC_H5 OUTPUT [--pixel-km D] [--latlon] [--title T]");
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
        let g = hdf5::File::open(Path::new(&a[1]).join("sector-states.h5"))?;
        let mids: Vec<Frame> = read_vec(&g, "mid_frames")?.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
        let v = mids[mids.len() / 2].view();
        let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        let o = v.map(|x| x / n);
        let (lon0, lat0) = (o[1].atan2(o[0]), o[2].asin());
        let ex = [-lon0.sin(), lon0.cos(), 0.];
        let ey = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
        let m = (R / px).ceil() as usize + 2;
        let xe: Vec<f64> = (0..=2 * m).map(|i| (i as f64 - m as f64) * px).collect();
        let mut vals = vec![f64::NAN; 4 * m * m];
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
            "Sky-plane east (km)",
            "Sky-plane north (km)",
            format!("orthographic view from the radar, sub-radar point {:.1}° {}, {:.1}° E", lat0.to_degrees().abs(), if lat0 < 0. { "S" } else { "N" }, lon0.to_degrees().rem_euclid(360.)),
        )
    };
    let mut fin: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(!fin.is_empty(), "no mapped pixels");
    fin.sort_by(f64::total_cmp);
    let (lo, hi) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100]);
    let med = fin[fin.len() / 2];
    let shown: Vec<f64> = vals.iter().map(|v| if v.is_finite() { (v.clamp(lo, hi)) - med } else { lo - med }).collect();
    let (w, hgt) = if latlon { (240., 160.) } else { (200., 215.) };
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
        ax.xticks = vec![-1500., -1000., -500., 0., 500., 1000., 1500.];
        ax.yticks = ax.xticks.clone();
    }
    let (pw, ph) = if latlon { (200., 100.) } else { (160., 160.) };
    let mut p = Panel::new(Rect::new(24., 22., pw, ph), ax);
    p.push(Layer::Pcolormesh(Field::new(xe, ye, shown, sc)?));
    fig.panels.push(p);
    let ticks: Vec<f64> = {
        let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 7.).unwrap_or(20.);
        (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect()
    };
    let mut bar = Colorbar::new(Rect::new(24., 22. + ph + 16., pw, 2.5), sc, "Power relative to the map median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.heading(title, Some(&format!("Focused delay-Doppler patches on LOLA LDEM\\_64, 27 November 2026; {sub}")))?;
    fig.save(&a[3])?;
    Ok(())
}
