//! Render an LROC WAC cutout made by lroc-patch on its patch grid.
//!
//! plot-lroc LROC_H5 OUTPUT [TITLE]
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: plot-lroc LROC_H5 OUTPUT [TITLE]");
    let h = hdf5::File::open(&a[1])?;
    let v = h.dataset("lroc_wac")?.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let north = read_vec(&h, "north_km")?;
    let c = read_vec(&h, "centre_lon_lat_deg")?;
    let step = east[1] - east[0];
    let edges = |x: &[f64]| (0..=x.len()).map(|i| x[0] + (i as f64 - 0.5) * step).collect::<Vec<_>>();
    let (xe, ye) = (edges(&east), edges(&north));
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    s.sort_by(f64::total_cmp);
    let (lo, hi) = (s[s.len() / 100], s[s.len() * 99 / 100]);
    let width = xe[xe.len() - 1] - xe[0];
    let tick = [10., 20., 30., 50., 100.].into_iter().find(|t| width / t <= 5.).unwrap_or(200.);
    let ticks: Vec<f64> = ((xe[0] / tick).ceil() as i32..=(xe[xe.len() - 1] / tick).floor() as i32).map(|i| i as f64 * tick).collect();
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 150.;
    fig.height_mm = 150.;
    fig.raster_dpi = 200.;
    let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([xe[0], xe[xe.len() - 1]], [ye[0], ye[ye.len() - 1]], "East of patch centre (km)", "North of patch centre (km)");
    ax.xticks = ticks.clone();
    ax.yticks = ticks;
    let mut p = Panel::new(Rect::new(22., 22., 114., 114.), ax);
    p.push(Layer::Pcolormesh(Field::new(xe, ye, v.iter().map(|x| x.clamp(lo, hi)).collect(), sc)?));
    fig.panels.push(p);
    let title = a.get(2).map(|s| s.as_str()).unwrap_or("Patch");
    fig.heading(
        format!("{title}: {:.2}° {}, {:.2}° E", c[1].abs(), if c[1] < 0. { "S" } else { "N" }, c[0].rem_euclid(360.)),
        Some("LROC WAC morphologic mosaic, 100 m, on the patch grid"),
    )?;
    fig.save(&a[2])?;
    Ok(())
}
