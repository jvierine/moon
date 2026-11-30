//! Plot per-look Doppler errors measured by look-drift at several patches.
//!
//! plot-doppler-errors OUTPUT WIDTH_MM HEIGHT_MM NAME=DRIFT_H5...
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 5, "usage: plot-doppler-errors OUTPUT WIDTH_MM HEIGHT_MM NAME=DRIFT_H5...");
    let (w, h): (f64, f64) = (a[2].parse()?, a[3].parse()?);
    let mut sites = Vec::new();
    for spec in &a[4..] {
        let (name, path) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected NAME=PATH"))?;
        let f = hdf5::File::open(path)?;
        let t = read_vec(&f, "centre_utc_s")?;
        let df = read_vec(&f, "doppler_error_hz")?;
        sites.push((name.to_string(), t, df));
    }
    let day0 = (sites[0].1[0] / 86400.).floor() * 86400.;
    let hours = |t: f64| (t - day0) / 3600.;
    let (mut lo, mut hi) = (0f64, 0f64);
    for (_, _, df) in &sites {
        for v in df {
            lo = lo.min(v * 1e3);
            hi = hi.max(v * 1e3);
        }
    }
    let (lo, hi) = ((lo - 1.).floor(), (hi + 1.).ceil());
    let mut f = Figure::new(IntendedUse::Custom { width_mm: w, font_pt: 9. });
    f.width_mm = w;
    f.height_mm = h;
    let mut ax = Axes::new([16.9, 20.85], [lo, hi], "Look centre (UT hours)", "Doppler error (mHz)");
    ax.xticks = vec![17., 18., 19., 20.];
    let mut p = Panel::new(Rect::new(16., 18., w - 22., h - 31.), ax);
    let mut zero = Line::new(vec![[16.9, 0.], [20.85, 0.]], "#9a9a9a");
    zero.width_pt = 0.6;
    zero.dash = Some("1.5 1.5".into());
    p.push(Layer::Line(zero));
    for (name, t, df) in &sites {
        p.plot(t.iter().zip(df).map(|(&x, &y)| [hours(x), y * 1e3]).collect(), name.clone());
    }
    p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(p);
    f.save(&a[1])?;
    Ok(())
}
