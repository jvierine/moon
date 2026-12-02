//! Side-by-side combined patch images for a memo figure (no titles).
//!
//! plot-equator-patches OUTPUT COMBINED_H5...
//! Each COMBINED_H5 is a combine-looks product (normalized_look_power with one plane, east_km).
//! Panels are drawn in a row with a shared grayscale scale (1st..99th percentile of all shown
//! cells; each panel in dB relative to its own median; black low, white high) and labels (a), (b), ...
use anyhow::{ensure, Result};
use lunar_sar::{power_colormap, read_vec};
use rustplotlib::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: plot-equator-patches OUTPUT COMBINED_H5...");
    let mut images = Vec::new();
    for path in &a[2..] {
        let h = hdf5::File::open(path)?;
        let ds = h.dataset("normalized_look_power")?;
        let n = ds.shape()[1];
        let p = ds.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let db: Vec<f64> = p[..n * n].iter().map(|v| if v.is_finite() && *v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
        // Each panel relative to its own median, so the scale compares contrast, not level.
        let mut fin: Vec<f64> = db.iter().copied().filter(|v| v.is_finite()).collect();
        ensure!(fin.len() > 100, "{path}: too few cells");
        fin.sort_by(f64::total_cmp);
        let med = fin[fin.len() / 2];
        images.push((n, east, db.iter().map(|v| v - med).collect::<Vec<f64>>()));
    }
    let mut all: Vec<f64> = images.iter().flat_map(|(_, _, d)| d.iter().copied().filter(|v| v.is_finite())).collect();
    all.sort_by(f64::total_cmp);
    let (lo, hi) = (all[all.len() / 100], all[all.len() * 99 / 100]);
    let k = images.len() as f64;
    let w = 44.;
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 9. });
    fig.width_mm = 170.;
    fig.height_mm = 78.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
    let gap = (166. - 14. - k * w) / (k - 1.).max(1.);
    for (i, (n, east, db)) in images.into_iter().enumerate() {
        let d = east[1] - east[0];
        let edges: Vec<f64> = (0..=n).map(|j| east[0] - 0.5 * d + j as f64 * d).collect();
        let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", if i == 0 { "North (km)" } else { "" });
        ax.xticks = vec![-50., 0., 50.];
        ax.yticks = vec![-50., 0., 50.];
        let x0 = 14. + i as f64 * (w + gap);
        let mut panel = Panel::new(Rect::new(x0, 6., w, w), ax);
        let shown: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) } else { lo }).collect();
        panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, shown, sc)?));
        panel.labels.push(Label::new(format!("({})", (b'a' + i as u8) as char), x0 - 7., 5.));
        fig.panels.push(panel);
    }
    let st = [1., 2., 4., 5.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(10.);
    let ticks: Vec<f64> = ((lo / st).ceil() as i32..=(hi / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(14., 62., 170. - 28., 2.), sc, "Power relative to the panel median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(&a[1])?;
    Ok(())
}
