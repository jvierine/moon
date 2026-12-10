//! Plot bistatic link tests: leading-edge delay residuals after an offset-plus-drift fit, and the
//! wrapped Moon-centre Doppler residual against the ephemeris for the recorded and the conjugated
//! data hypotheses.
//!
//! plot-bistatic-calibration IN.h5 OUT.png
//!
//! IN.h5 has one group per day with edge_utc_s, edge_residual_samples, edge_used, doppler_utc_s,
//! doppler_residual_as_recorded_hz, doppler_residual_conjugated_hz, local_time_offset_s and the
//! file attribute sample_s.
use anyhow::{ensure, Result};
/// Read a 1-D f64 dataset from a group.
fn read_vec(g: &hdf5::Group, name: &str) -> Result<Vec<f64>> {
    Ok(g.dataset(name)?.read_raw::<f64>()?)
}
use rustplotlib::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 3, "usage: plot-bistatic-calibration IN.h5 OUT.png");
    let h = hdf5::File::open(&a[1])?;
    let sample_us = h.attr("sample_s")?.read_scalar::<f64>()? * 1e6;
    let mut days: Vec<String> = h.member_names()?;
    days.sort();
    // A .pdf output is a memo figure: article width, panel letters, no titles or footnote.
    let article = a[2].ends_with(".pdf");
    let mut f = if article {
        ArticleLayout::new(179.32, 10.)?.figure(1., 102.)?
    } else {
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 158.;
        f.raster_dpi = 150.;
        f
    };
    let (cx, cw, dx, ry, rh, top) = if article { (17., 74., 86., 50., 34., 4.) } else { (24., 83., 100., 70., 52., 14.) };
    let ms = if article { 1.6 } else { 2.2 };
    let letter = |i: usize| ["(a)", "(b)", "(c)", "(d)"][i];
    for (col, d) in days.iter().enumerate() {
        let g = h.group(d)?;
        let lt0 = read_vec(&g, "local_time_offset_s")?[0];
        let hours = |v: &[f64]| v.iter().map(|t| (t - lt0) / 3600.).collect::<Vec<f64>>();
        let te = hours(&read_vec(&g, "edge_utc_s")?);
        let re = read_vec(&g, "edge_residual_samples")?;
        let used = g.dataset("edge_used")?.read_raw::<i8>()?.iter().map(|&v| v as f64).collect::<Vec<f64>>();
        let td = hours(&read_vec(&g, "doppler_utc_s")?);
        let ra = read_vec(&g, "doppler_residual_as_recorded_hz")?;
        let rc = read_vec(&g, "doppler_residual_conjugated_hz")?;
        let (x0, x1) = (te.iter().chain(&td).cloned().fold(f64::INFINITY, f64::min).floor(), te.iter().chain(&td).cloned().fold(f64::NEG_INFINITY, f64::max).ceil());
        let date = format!("{}-{}-{}", &d[..4], &d[4..6], &d[6..]);
        let x0 = x0.max(te[0].floor());
        // Top: delay residual (microseconds).
        let mut ax = Axes::new([x0, x1], [-30., 30.], "Beijing time (h)", if col == 0 { if article { "Delay residual ($\\mu$s)" } else { "Leading-edge delay residual ($\\mu$s)" } } else { "" });
        ax.yticks = vec![-30., -15., 0., 15., 30.];
        let mut p = Panel::new(Rect::new(cx + col as f64 * dx, top, cw, rh), ax);
        let good: Vec<[f64; 2]> = te.iter().zip(&re).zip(&used).filter(|(_, u)| **u > 0.5).map(|((t, r), _)| [*t, r * sample_us]).collect();
        let bad: Vec<[f64; 2]> = te.iter().zip(&re).zip(&used).filter(|(_, u)| **u <= 0.5).map(|((t, r), _)| [*t, (r * sample_us).clamp(-29., 29.)]).collect();
        let _ = p.marker_groups(&[
            MarkerGroup { label: "Used", points: &good, style: MarkerStyle { shape: MarkerShape::Circle, size_pt: ms, color: [0., 0., 0.] } },
            MarkerGroup { label: "Rejected (clipped)", points: &bad, style: MarkerStyle { shape: MarkerShape::Square, size_pt: ms, color: [0.65, 0.65, 0.65] } },
        ])?;
        if article {
            p.label_at(letter(col), [x0 + 0.04 * (x1 - x0), 24.]);
        } else {
            f.labels.push(Label::new(date.clone(), 65. + col as f64 * 100., 8.));
        }
        f.panels.push(p);
        // Bottom: wrapped Doppler residual for both data hypotheses.
        let mut ax = Axes::new([x0, x1], [-8.5, 8.5], "Beijing time (h)", if col == 0 { if article { "Doppler residual (Hz)" } else { "Wrapped Doppler residual (Hz)" } } else { "" });
        ax.yticks = vec![-8., -4., 0., 4., 8.];
        let mut p = Panel::new(Rect::new(cx + col as f64 * dx, top + ry, cw, rh), ax);
        let pa: Vec<[f64; 2]> = td.iter().zip(&ra).map(|(t, r)| [*t, (r - mean_circ(&ra)).clamp(-8.4, 8.4)]).collect();
        let pc: Vec<[f64; 2]> = td.iter().zip(&rc).map(|(t, r)| [*t, (r - mean_circ(&rc)).clamp(-8.4, 8.4)]).collect();
        let _ = p.marker_groups(&[
            MarkerGroup { label: "Data as recorded", points: &pa, style: MarkerStyle { shape: MarkerShape::Circle, size_pt: ms, color: [0., 0., 0.] } },
            MarkerGroup { label: "Data conjugated", points: &pc, style: MarkerStyle { shape: MarkerShape::Square, size_pt: ms, color: [0.65, 0.65, 0.65] } },
        ])?;
        if article {
            p.label_at(letter(2 + col), [x0 + 0.04 * (x1 - x0), 6.8]);
        }
        f.panels.push(p);
    }
    if article {
        let name = std::path::Path::new(&a[2]).file_name().unwrap().to_string_lossy().to_string();
        f.save_for_article(&a[2], &format!("figures/memo116/{name}"))?;
    } else {
        f.labels.push(Label::new("Lower panels: filled circles, data as recorded; grey squares, data conjugated".to_string(), 110., 153.));
        f.save(&a[2])?;
    }
    Ok(())
}

/// Plain mean, to centre the already-unwrapped residuals on the display.
fn mean_circ(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}
