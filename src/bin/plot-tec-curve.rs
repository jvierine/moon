//! Plot the slant-TEC curve used as the focusing carrier phase.
//!
//! plot-tec-curve JOINT_H5 OUTPUT
//! (a) slant TEC change about 18:52 UT: the joint leading-edge/LROC slow fit with its 1-sigma
//! band, and the slow fit plus the autofocus variation (the curve written by tec-phase);
//! (b) its rate, the slow fit analytically and the total as a 10-minute centred difference.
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
    anyhow::ensure!(a.len() == 3, "usage: plot-tec-curve JOINT_H5 OUTPUT");
    let h = hdf5::File::open(&a[1])?;
    let r = |k: &str| read_vec(&h, k);
    let (tt, ts, tsig) = (r("tec_hours_ut")?, r("tec_slow_tecu")?, r("tec_slow_sigma_tecu")?);
    let (ft, ftot) = (r("fast_hours_ut")?, r("tec_total_tecu")?);
    let p = r("parameters")?;
    let mid = (1795798318.95225_f64 + 7200.) % 86400. / 3600.;
    let lo: Vec<f64> = ts.iter().zip(&tsig).map(|(a, b)| a - b).collect();
    let hi: Vec<f64> = ts.iter().zip(&tsig).map(|(a, b)| a + b).collect();
    let slow_rate: Vec<f64> = tt.iter().map(|t| p[2] + 2. * p[3] * (t - mid)).collect();
    let k = 30; // 10 s samples: +-5 min
    let (rt, rv): (Vec<f64>, Vec<f64>) = (k..ftot.len() - k).map(|i| (ft[i], (ftot[i + k] - ftot[i - k]) / (ft[i + k] - ft[i - k]))).unzip();
    let x = [ft[0].min(tt[0]), ft[ft.len() - 1].max(tt[tt.len() - 1])];
    let ticks: Vec<f64> = (x[0].ceil() as i32..=x[1].floor() as i32).map(|v| v as f64).collect();
    let mut f = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    f.width_mm = 170.;
    f.height_mm = 160.;

    let mut ax = Axes::new(x, range(&[&lo, &hi, &ftot]), "", "Slant TEC change (TECU)");
    ax.xticks = ticks.clone();
    let mut pa = Panel::new(Rect::new(20., 30., 140., 50.), ax);
    pa.uncertainty_band(&tt, &lo, &hi, "#999999", 0.35)?;
    pa.plot(pairs(&tt, &ts), "Slow fit (leading edge + LROC Doppler)");
    pa.plot(pairs(&ft, &ftot), "Focusing curve (plus autofocus variation)");
    pa.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(pa);

    let mut ax = Axes::new(x, range(&[&slow_rate, &rv]), "Time (UT hours)", "TEC rate (TECU/h)");
    ax.xticks = ticks;
    let mut pb = Panel::new(Rect::new(20., 100., 140., 45.), ax);
    pb.plot(pairs(&tt, &slow_rate), "Slow fit");
    pb.plot(pairs(&rt, &rv), "Focusing curve, 10 min difference");
    pb.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(pb);
    f.panels[0].labels.push(Label::new("(a)", 5., 28.));
    f.panels[1].labels.push(Label::new("(b)", 5., 98.));
    f.save(&a[2])?;
    Ok(())
}
