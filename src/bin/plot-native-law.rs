//! Plot a native empirical scattering law: measured power, smooth fit and noise equivalent,
//! with an optional second law for comparison, and the measured/fit ratio.
//!
//! plot-native-law LAW_H5 OUT_PNG [--compare LAW_H5 LABEL]
use anyhow::Result;
use lunar_sar::{scattering::EmpiricalProfile, *};
use rustplotlib::*;
#[path = "patch_support/scatter.rs"]
#[allow(dead_code)]
mod scatter;
fn stamp(t: f64) -> String {
    chrono::DateTime::from_timestamp(t.floor() as i64, 0).map(|d| d.format("%Y-%m-%d %H:%M").to_string()).unwrap_or_default()
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let theta = read_vec(&h, "incidence_angle_rad")?;
    let empirical = read_vec(&h, "empirical_relative_scattering")?;
    let noise = read_vec(&h, "noise_per_unit_jacobian")?;
    let ext = read_vec(&h, "utc_extent_s")?;
    let profile = EmpiricalProfile::from_product(&h)?;
    let reference = profile.value(45f64.to_radians()).unwrap();
    let compare = match a.iter().position(|v| v == "--compare") {
        Some(i) => {
            // Empirical products are evaluated through their profile; older products hold
            // analytic-law nodes (scatter::law).
            let c = hdf5::File::open(&a[i + 1])?;
            let db: Vec<[f64; 2]> = if c.link_exists("incidence_angle_rad") {
                let p = EmpiricalProfile::from_product(&c)?;
                let r = p.value(45f64.to_radians()).unwrap();
                (0..900).filter_map(|k| { let t = (k as f64 + 0.5) / 10.; p.value(t.to_radians()).map(|v| [t, 10. * (v / r).log10()]) }).collect()
            } else {
                let nodes = read_vec(&c, "parameters")?;
                let r = scatter::law(45., &nodes);
                (0..900).map(|k| { let t = (k as f64 + 0.5) / 10.; [t, 10. * (scatter::law(t.max(0.5), &nodes) / r).log10()] }).collect()
            };
            Some((db, a[i + 2].clone()))
        }
        None => None,
    };
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 120.;
    f.raster_dpi = 150.;
    let fit_line = |t0: f64, t1: f64| -> Vec<[f64; 2]> {
        (0..2001).map(|i| {
            let t = t0 + (t1 - t0) * i as f64 / 2000.;
            [t.to_degrees(), 10. * (profile.value(t).unwrap() / reference).log10()]
        }).collect()
    };
    let (t0, t1) = (theta[0], *theta.last().unwrap());
    for axis in 0..2 {
        // Left: whole law; right: the central 20 degrees.
        let mut ax = Axes::new(if axis == 0 { [0., 90.] } else { [0., 20.] }, if axis == 0 { [-35., 40.] } else { [-5., 40.] }, "Spherical incidence angle (degrees)", if axis == 0 { "Relative scattering (dB)" } else { "" });
        ax.xticks = if axis == 0 { vec![0., 15., 30., 45., 60., 75., 90.] } else { vec![0., 5., 10., 15., 20.] };
        let mut panel = Panel::new(Rect::new(24. + axis as f64 * 100., 14., 83., 80.), ax);
        if axis == 0 {
            let points: Vec<[f64; 2]> = theta.iter().zip(&empirical).map(|(t, v)| [t.to_degrees(), 10. * (v / reference).log10()]).collect();
            let _ = panel.marker_groups(&[MarkerGroup { label: "Measured power", points: &points, style: MarkerStyle { shape: MarkerShape::Circle, size_pt: 2.7, color: [0.5, 0.5, 0.5] } }])?;
            let mut fit = Line::new(fit_line(t0, t1), "#000000");
            fit.width_pt = 1.5;
            panel.push(Layer::Line(fit));
            let mut floor = Line::new(theta.iter().zip(&noise).map(|(t, n)| [t.to_degrees(), 10. * (n / reference).log10()]).collect(), "#bbbbbb");
            floor.dash = Some("2,4".into());
            panel.push(Layer::Line(floor));
            let mut entries = vec![
                LegendEntry::outlined_marker("Measured power", MarkerShape::Circle, "#808080"),
                LegendEntry::line("Smooth fit", "#000000"),
                LegendEntry { label: "Noise equivalent".into(), symbol: LegendSymbol::Line { color: "#bbbbbb".into(), width_pt: 1.1, dash: Some("2,4".into()) } },
            ];
            if let Some((p, label)) = &compare {
                let mut l = Line::new(p.iter().filter(|v| v[1].is_finite()).copied().collect(), "#666666");
                l.dash = Some("6,3".into());
                l.width_pt = 1.1;
                panel.push(Layer::Line(l));
                entries.push(LegendEntry { label: label.clone(), symbol: LegendSymbol::Line { color: "#666666".into(), width_pt: 1.1, dash: Some("6,3".into()) } });
            }
            panel.legend = Some(Legend::new(entries));
        } else {
            let points: Vec<[f64; 2]> = theta.iter().zip(&empirical).filter(|(t, _)| t.to_degrees() <= 20.).map(|(t, v)| [t.to_degrees(), 10. * (v / reference).log10()]).collect();
            let _ = panel.marker_groups(&[MarkerGroup { label: "Measured power", points: &points, style: MarkerStyle { shape: MarkerShape::Circle, size_pt: 2.7, color: [0.5, 0.5, 0.5] } }])?;
            let mut fit = Line::new(fit_line(t0, t1.min(20f64.to_radians())), "#000000");
            fit.width_pt = 1.5;
            panel.push(Layer::Line(fit));
            if let Some((p, _)) = &compare {
                let mut l = Line::new(p.iter().filter(|v| v[1].is_finite() && v[0] <= 20.).copied().collect(), "#666666");
                l.dash = Some("6,3".into());
                l.width_pt = 1.1;
                panel.push(Layer::Line(l));
            }
        }
        f.panels.push(panel);
    }
    f.labels.push(Label::new(format!("Native echoes {} to {} UTC; smooth empirical fit", stamp(ext[0]), &stamp(ext[1])[11..]), 110., 112.));
    f.save(&a[2])?;
    Ok(())
}
