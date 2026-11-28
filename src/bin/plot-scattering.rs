use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]).join("full-20m");
    let h = hdf5::File::open(dir.join("scattering-law.h5"))?;
    let theta = read_vec(&h, "incidence_angle_rad")?;
    let empirical = read_vec(&h, "empirical_relative_scattering")?;
    let model = read_vec(&h, "fitted_relative_scattering")?;
    let noise = read_vec(&h, "noise_per_unit_jacobian")?;
    let pars = read_vec(&h, "parameters_c_p_a_d_score")?;
    let reference = lunar_sar::scattering::law(45f64.to_radians(), &pars);
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 135.;
    f.raster_dpi = 150.;
    for axis in 0..2 {
        let range = if axis == 0 { [-35., 55.] } else { [-20., 80.] };
        let mut ax = Axes::new(
            [0., 90.],
            range,
            "Spherical incidence angle (degrees)",
            if axis == 0 {
                "Relative scattering (dB)"
            } else {
                "Predicted signal / noise (dB)"
            },
        );
        ax.xticks = vec![0., 15., 30., 45., 60., 75., 90.];
        let mut panel = Panel::new(Rect::new(24. + axis as f64 * 100., 24., 83., 81.), ax);
        if axis == 0 {
            let points = theta
                .iter()
                .zip(&empirical)
                .map(|(t, v)| {
                    [
                        t.to_degrees(),
                        if *v > 0. {
                            10. * (v / reference).log10()
                        } else {
                            f64::NAN
                        },
                    ]
                })
                .collect();
            panel.push(Layer::Line(Line::new(points, "#000000")));
            let mut curve = Line::new(
                theta
                    .iter()
                    .zip(&model)
                    .map(|(t, v)| [t.to_degrees(), 10. * (v / reference).log10()])
                    .collect(),
                "#888888",
            );
            curve.dash = Some("5,3".into());
            panel.push(Layer::Line(curve));
            panel.legend = Some(Legend::new(vec![
                LegendEntry::line("Empirical mean", "#000000"),
                LegendEntry {
                    label: "Fitted envelope".into(),
                    symbol: LegendSymbol::Line {
                        color: "#888888".into(),
                        width_pt: 1.5,
                        dash: Some("5,3".into()),
                    },
                },
            ]));
        } else {
            panel.push(Layer::Line(Line::new(
                theta
                    .iter()
                    .zip(&model)
                    .zip(&noise)
                    .map(|((t, s), n)| [t.to_degrees(), 10. * (s / n).log10()])
                    .collect(),
                "#000000",
            )));
            let mut threshold = Line::new(
                vec![[0., 10. * 3f64.log10()], [90., 10. * 3f64.log10()]],
                "#888888",
            );
            threshold.dash = Some("4,3".into());
            panel.push(Layer::Line(threshold));
        }
        f.panels.push(panel);
    }
    f.heading(
        "Empirical lunar scattering envelope",
        Some("19:20–19:40 UTC; pooled branches; off-Moon noise and cell-area correction"),
    )?;
    f.labels.push(Label::new(format!("Effective fit: C = {:.2}, p = {:.2}; uncalibrated beam and polarization; no phase sharpening",pars[0],pars[1]),110.,128.));
    f.save(dir.join("scattering-envelope.png"))?;
    Ok(())
}
