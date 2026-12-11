//! Plot the disc-outline fit of short FAST range-Doppler looks against time.
//!
//! plot-outline-fit IN_H5 OUTPUT
//! IN_H5: t_min, doppler_hz (Doppler error of the Moon-centre model), delay_us (leading-edge error),
//! dwell_start_min, dwell_end_min (FAST dwells, shaded alternately and named from dwell_name above the
//! top panel). (a) Doppler error, (b) delay error.
use anyhow::Result;
use lunar_sar::read_vec;
use rustplotlib::*;

fn pairs(x: &[f64], y: &[f64]) -> Vec<[f64; 2]> {
    x.iter().zip(y).map(|(a, b)| [*a, *b]).collect()
}
fn range(v: &[f64]) -> [f64; 2] {
    let lo = v.iter().cloned().fold(f64::MAX, f64::min);
    let hi = v.iter().cloned().fold(f64::MIN, f64::max);
    let pad = 0.08 * (hi - lo);
    [lo - pad, hi + pad]
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    anyhow::ensure!(a.len() == 3, "usage: plot-outline-fit IN_H5 OUTPUT");
    let h = hdf5::File::open(&a[1])?;
    let (t, f, d) = (read_vec(&h, "t_min")?, read_vec(&h, "doppler_hz")?, read_vec(&h, "delay_us")?);
    let (s0, s1) = (read_vec(&h, "dwell_start_min")?, read_vec(&h, "dwell_end_min")?);
    let x = [t[0], t[t.len() - 1]];
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    fig.width_mm = 170.;
    fig.height_mm = 168.;
    for (k, (y, lab)) in [(&f, "Doppler error (Hz)"), (&d, "Delay error ($\\mu$s)")].into_iter().enumerate() {
        let yr = range(y);
        let ax = Axes::new(x, yr, if k == 1 { "Time from start of recording (min)" } else { "" }, lab);
        let mut p = Panel::new(Rect::new(20., 24. + 76. * k as f64, 140., 52.), ax);
        for (i, (a0, a1)) in s0.iter().zip(&s1).enumerate() {
            if i % 2 == 0 {
                p.uncertainty_band(&[*a0, *a1], &[yr[0], yr[0]], &[yr[1], yr[1]], "#999999", 0.25)?;
            }
        }
        p.plot(pairs(&t, y), "Disc-outline fit, 30 s looks");
        // optional per-dwell Doppler of the phase actually used for focusing, one segment per dwell
        if k == 0 {
            if let (Ok(mt), Ok(mf)) = (read_vec(&h, "model_t_min"), read_vec(&h, "model_doppler_hz")) {
                // one series, broken between dwells by non-finite points
                let mut seg: Vec<[f64; 2]> = Vec::new();
                for (a0, a1) in s0.iter().zip(&s1) {
                    seg.extend(mt.iter().zip(&mf).filter(|(x, _)| *x >= a0 && *x < a1).map(|(x, v)| [*x, *v]));
                    seg.push([f64::NAN, f64::NAN]);
                }
                p.plot(seg, "Focusing start phase (per dwell)");
            }
        }
        if k == 1 { p.legend = None; } else if let Some(l) = p.legend.as_mut() { l.position = LegendPosition::OutsideAboveCenter; }
        fig.panels.push(p);
    }
    // dwell names above the top panel, centred on each dwell's time band
    if let Ok(names) = h.dataset("dwell_name").and_then(|d| d.read_1d::<hdf5::types::VarLenUnicode>()) {
        for (nm, (a0, a1)) in names.iter().zip(s0.iter().zip(&s1)) {
            let xm = 20. + 140. * (0.5 * (a0 + a1) - x[0]) / (x[1] - x[0]);
            fig.panels[1].labels.push(Label::new(nm.as_str(), xm - 3., 93.));
        }
    }
    fig.panels[0].labels.push(Label::new("(a)", 5., 22.));
    fig.panels[1].labels.push(Label::new("(b)", 5., 98.));
    fig.save(&a[2])?;
    Ok(())
}
