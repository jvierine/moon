//! Plot the slant-TEC rate of a focusing phase and its integral.
//!
//! plot-tec-rate PHASE_H5 OUTPUT [--reference PHASE_H5] [--smooth SECONDS] [--labels NAME REF_NAME]
//! PHASE_H5 holds utc_s and tec_tecu (tec-phase or autofocus output). (a) dTEC/dt from
//! differences of adjacent samples, shown as a centred running mean over --smooth seconds
//! (default 120) on top of the unsmoothed differences; (b) the TEC change since the first
//! sample, the trapezoidal integral of the unsmoothed rate. --reference adds a second curve
//! (e.g. the slow fit alone) to both panels and a third panel with the difference
//! PHASE - reference in TECU. --labels names the two curves (default: the rate integral and
//! "Slow fit alone"). The two-way carrier Doppler shift is
//! 6.11 mHz per mTECU/s at 440 MHz.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

fn pairs(x: &[f64], y: &[f64]) -> Vec<[f64; 2]> {
    x.iter().zip(y).map(|(a, b)| [*a, *b]).collect()
}
fn range(v: &[&[f64]]) -> [f64; 2] {
    let lo = v.iter().flat_map(|s| s.iter()).cloned().filter(|x| x.is_finite()).fold(f64::MAX, f64::min);
    let hi = v.iter().flat_map(|s| s.iter()).cloned().filter(|x| x.is_finite()).fold(f64::MIN, f64::max);
    let pad = 0.06 * (hi - lo);
    [lo - pad, hi + pad]
}

/// UT hours, rate (mTECU/s) at interval midpoints, and the integral (TECU) at the samples.
fn curves(path: &str) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let h = hdf5::File::open(path)?;
    let (t, tec) = (read_vec(&h, "utc_s")?, read_vec(&h, "tec_tecu")?);
    ensure!(t.len() == tec.len() && t.len() > 3, "{path}: utc_s and tec_tecu must match");
    let hours: Vec<f64> = t.iter().map(|x| x.rem_euclid(86400.) / 3600.).collect();
    let mid: Vec<f64> = hours.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let rate: Vec<f64> = (1..t.len()).map(|i| 1e3 * (tec[i] - tec[i - 1]) / (t[i] - t[i - 1])).collect();
    let mut integral = vec![0.];
    for i in 1..t.len() {
        integral.push(integral[i - 1] + 1e-3 * rate[i - 1] * (t[i] - t[i - 1]));
    }
    Ok((hours, mid, rate, integral))
}

fn running_mean(x: &[f64], half: usize) -> Vec<f64> {
    (0..x.len())
        .map(|i| {
            let (a, b) = (i.saturating_sub(half), (i + half + 1).min(x.len()));
            x[a..b].iter().sum::<f64>() / (b - a) as f64
        })
        .collect()
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let reference = take("--reference");
    let smooth: f64 = take("--smooth").map(|s| s.parse()).transpose()?.unwrap_or(120.);
    let labels: Option<(String, String)> = a.iter().position(|v| v == "--labels").map(|i| {
        let v: Vec<String> = a.drain(i..i + 3).collect();
        (v[1].clone(), v[2].clone())
    });
    let (name, ref_name) = labels.unwrap_or(("Integral of the rate".into(), "Slow fit alone".into()));
    ensure!(a.len() == 3, "usage: plot-tec-rate PHASE_H5 OUTPUT [--reference PHASE_H5] [--smooth SECONDS]");
    let (hours, mid, rate, tec) = curves(&a[1])?;
    let dt = (hours[1] - hours[0]) * 3600.;
    let half = ((0.5 * smooth / dt).round() as usize).max(1);
    let smoothed = running_mean(&rate, half);
    let reference = reference.as_deref().map(curves).transpose()?;

    let x = [hours[0], hours[hours.len() - 1]];
    let ticks: Vec<f64> = (x[0].ceil() as i32..=x[1].floor() as i32).map(|v| v as f64).collect();
    let mut f = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    f.width_mm = 170.;
    f.height_mm = 160.;

    let mut yr: Vec<&[f64]> = vec![&smoothed];
    if let Some(r) = &reference {
        yr.push(&r.2);
    }
    // The unsmoothed differences can be large; scale the panel to the smoothed rate and clip.
    let mut ry = range(&yr);
    let spread = 0.6 * (ry[1] - ry[0]);
    ry = [ry[0] - spread, ry[1] + spread];
    let clipped: Vec<f64> = rate.iter().map(|v| v.clamp(ry[0], ry[1])).collect();
    let mut ax = Axes::new(x, ry, "", "dTEC/dt (mTECU/s)");
    ax.xticks = ticks.clone();
    let mut pa = Panel::new(Rect::new(20., 30., 140., 50.), ax);
    pa.plot(pairs(&mid, &clipped), &format!("{:.0} s differences", dt));
    pa.plot(pairs(&mid, &smoothed), &format!("{:.0} s running mean", 2. * half as f64 * dt + dt));
    if let Some(r) = &reference {
        pa.plot(pairs(&r.1, &r.2), &ref_name);
    }
    pa.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(pa);

    let mut yt: Vec<&[f64]> = vec![&tec];
    if let Some(r) = &reference {
        yt.push(&r.3);
    }
    let mut ax = Axes::new(x, range(&yt), "Time (UT hours)", "TEC change (TECU)");
    ax.xticks = ticks;
    let mut pb = Panel::new(Rect::new(20., 100., 140., 45.), ax);
    pb.plot(pairs(&hours, &tec), &name);
    if let Some(r) = &reference {
        pb.plot(pairs(&r.0, &r.3), &ref_name);
    }
    pb.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
    f.panels.push(pb);
    if let Some(r) = &reference {
        // Reference interpolated onto this curve's samples (both integrals start at zero).
        let at = |x: f64| {
            let i = r.0.partition_point(|&s| s < x).clamp(1, r.0.len() - 1);
            let w = ((x - r.0[i - 1]) / (r.0[i] - r.0[i - 1])).clamp(0., 1.);
            r.3[i - 1] * (1. - w) + r.3[i] * w
        };
        let diff: Vec<f64> = tec.iter().zip(&hours).map(|(a, &h)| a - at(h)).collect();
        let mut ax = Axes::new(x, range(&[&diff]), "Time (UT hours)", "Difference (TECU)");
        ax.xticks = (x[0].ceil() as i32..=x[1].floor() as i32).map(|v| v as f64).collect();
        let mut pc = Panel::new(Rect::new(20., 165., 140., 35.), ax);
        pc.plot(pairs(&hours, &diff), &format!("{name} minus {ref_name}"));
        pc.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
        f.panels.push(pc);
        f.height_mm = 215.;
        if let Some(ax) = f.panels[1].axes.as_mut() {
            ax.xlabel = String::new();
        }
        f.panels[2].labels.push(Label::new("(c)", 3., 163.));
    }
    f.panels[0].labels.push(Label::new("(a)", 3., 28.));
    f.panels[1].labels.push(Label::new("(b)", 3., 98.));
    f.save(&a[2])?;
    let (lo, hi) = (smoothed.iter().cloned().fold(f64::MAX, f64::min), smoothed.iter().cloned().fold(f64::MIN, f64::max));
    println!("smoothed rate {lo:.3} to {hi:.3} mTECU/s; TEC change {:.3} TECU over {:.2} h", tec[tec.len() - 1], x[1] - x[0]);
    Ok(())
}
