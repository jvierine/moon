//! Plot the joint geometry/ionosphere fit (joint-geometry-tec.py product).
//!
//! plot-joint JOINT_H5 OUTPUT
//! (a) leading-edge delay error minus its constant, with the fitted time-tag plus group-delay
//! model and the time-tag part alone; (b) LROC Doppler error per look and model; (c) slant TEC
//! change about the observation midpoint: fitted slow part with 1-sigma band, and slow part plus
//! the autofocus phase variation.
use anyhow::Result;
use lunar_sar::read_vec;
use rustplotlib::*;

fn pairs(x: &[f64], y: &[f64]) -> Vec<[f64; 2]> {
    x.iter().zip(y).map(|(a, b)| [*a, *b]).collect()
}
fn range(v: &[&[f64]]) -> [f64; 2] {
    let lo = v.iter().flat_map(|s| s.iter()).cloned().fold(f64::MAX, f64::min);
    let hi = v.iter().flat_map(|s| s.iter()).cloned().fold(f64::MIN, f64::max);
    let pad = 0.08 * (hi - lo);
    [lo - pad, hi + pad]
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() == 3, "usage: plot-joint JOINT_H5 OUTPUT");
    let h = hdf5::File::open(&a[1])?;
    let r = |k: &str| read_vec(&h, k);
    let (et, er, em, eg) = (r("edge_hours_ut")?, r("edge_residual_us")?, r("edge_model_us")?, r("edge_timetag_us")?);
    let (lt, ld, lm) = (r("look_hours_ut")?, r("look_doppler_mhz")?, r("look_model_mhz")?);
    let (tt, ts, tsig) = (r("tec_hours_ut")?, r("tec_slow_tecu")?, r("tec_slow_sigma_tecu")?);
    let (ft, ftot) = (r("fast_hours_ut")?, r("tec_total_tecu")?);
    let x = [et[0].min(ft[0]), et[et.len() - 1].max(ft[ft.len() - 1])];
    let ticks: Vec<f64> = (x[0].ceil() as i32..=x[1].floor() as i32).map(|v| v as f64).collect();
    let mut f = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    f.width_mm = 170.;
    f.height_mm = 236.;
    let lo: Vec<f64> = ts.iter().zip(&tsig).map(|(a, b)| a - b).collect();
    let hi: Vec<f64> = ts.iter().zip(&tsig).map(|(a, b)| a + b).collect();

    let mut ax = Axes::new(x, range(&[&er, &em]), "", "Delay error (us)");
    ax.xticks = ticks.clone();
    let mut p = Panel::new(Rect::new(20., 24., 140., 44.), ax);
    p.plot(pairs(&et, &er), "Leading edge");
    p.plot(pairs(&et, &em), "Fit");
    p.plot(pairs(&et, &eg), "Time tag alone");
    p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(p);

    let mut ax = Axes::new(x, range(&[&ld, &lm]), "", "Doppler error (mHz)");
    ax.xticks = ticks.clone();
    let mut p = Panel::new(Rect::new(20., 100., 140., 44.), ax);
    p.plot(pairs(&lt, &ld), "LROC, four sites");
    p.plot(pairs(&lt, &lm), "Fit");
    p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(p);

    let mut ax = Axes::new(x, range(&[&lo, &hi, &ftot]), "Time (UT hours, 27 November 2026)", "Slant TEC change (TECU)");
    ax.xticks = ticks;
    let mut p = Panel::new(Rect::new(20., 176., 140., 44.), ax);
    p.uncertainty_band(&tt, &lo, &hi, "#999999", 0.35)?;
    p.plot(pairs(&tt, &ts), "Slow part");
    p.plot(pairs(&ft, &ftot), "Plus autofocus variation");
    p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(p);
    for (i, (lab, y)) in [("(a)", 22.), ("(b)", 98.), ("(c)", 174.)].into_iter().enumerate() {
        f.panels[i].labels.push(Label::new(lab, 5., y));
    }
    f.save(&a[2])?;
    Ok(())
}
