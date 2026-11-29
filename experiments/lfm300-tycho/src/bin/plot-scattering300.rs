use anyhow::Result;
use lunar_sar::{scattering::EmpiricalProfile, *};
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let hourly = true;
    let dir = Path::new(&a[1]);
    let h = hdf5::File::open(dir.join("scattering-law-native.h5"))?;
    let theta = read_vec(&h, "incidence_angle_rad")?;
    let empirical = read_vec(&h, "empirical_relative_scattering")?;
    let noise = read_vec(&h, "noise_per_unit_jacobian")?;
    let cv = if hourly {
        vec![]
    } else {
        read_vec(&h, "held_out_sector_angle_residual_db")?
    };
    let profile = EmpiricalProfile::from_product(&h)?;
    let reference = profile.value(45f64.to_radians()).unwrap();
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 130.;
    f.raster_dpi = 150.;
    for axis in 0..2 {
        let mut ax = Axes::new(
            [0., 90.],
            if axis == 0 {
                [-35., 30.]
            } else if hourly {
                [-1., 1.]
            } else {
                [-10., 10.]
            },
            "Spherical incidence angle (degrees)",
            if axis == 0 {
                "Relative scattering (dB)"
            } else {
                if hourly {
                    "Measured / smooth fit (dB)"
                } else {
                    "Held-out sector residual (dB)"
                }
            },
        );
        ax.xticks = vec![0., 15., 30., 45., 60., 75., 90.];
        let mut panel = Panel::new(Rect::new(24. + axis as f64 * 100., 24., 83., 80.), ax);
        if axis == 0 {
            let points: Vec<[f64; 2]> = theta
                .iter()
                .zip(&empirical)
                .map(|(t, v)| [t.to_degrees(), 10. * (v / reference).log10()])
                .collect();
            let _ = panel.marker_groups(&[MarkerGroup {
                label: "Measured power",
                points: &points,
                style: MarkerStyle {
                    shape: MarkerShape::Circle,
                    size_pt: 2.7,
                    color: [0.5, 0.5, 0.5],
                },
            }])?;
            let mut interpolation = Line::new(
                (0..2001)
                    .map(|i| {
                        let t = theta[0] + (theta.last().unwrap() - theta[0]) * i as f64 / 2000.;
                        [
                            t.to_degrees(),
                            10. * (profile
                                .value(t.clamp(theta[0], *theta.last().unwrap()))
                                .unwrap()
                                / reference)
                                .log10(),
                        ]
                    })
                    .collect(),
                "#000000",
            );
            interpolation.dash = None;
            interpolation.width_pt = 1.5;
            panel.push(Layer::Line(interpolation));
            let mut floor = Line::new(
                theta
                    .iter()
                    .zip(&noise)
                    .map(|(t, n)| [t.to_degrees(), 10. * (n / reference).log10()])
                    .collect(),
                "#bbbbbb",
            );
            floor.dash = Some("2,4".into());
            panel.push(Layer::Line(floor));
            let entry = |text: &str, c: &str, dash: &str| LegendEntry {
                label: text.into(),
                symbol: LegendSymbol::Line {
                    color: c.into(),
                    width_pt: 1.1,
                    dash: Some(dash.into()),
                },
            };
            panel.legend = Some(Legend::new(vec![
                LegendEntry::outlined_marker("Measured power", MarkerShape::Circle, "#808080"),
                LegendEntry::line("Smooth fit", "#000000"),
                entry("Noise equivalent", "#bbbbbb", "2,4"),
            ]));
        } else if hourly {
            panel.push(Layer::Line(Line::new(
                theta
                    .iter()
                    .zip(&empirical)
                    .map(|(t, measured)| {
                        [
                            t.to_degrees(),
                            10. * (measured / profile.value(*t).unwrap()).log10(),
                        ]
                    })
                    .collect(),
                "#000000",
            )));
        } else {
            for s in 0..8 {
                let points = cv
                    .chunks_exact(4)
                    .filter(|r| r[0] as usize == s)
                    .map(|r| [r[2].to_degrees(), r[3]])
                    .collect();
                let mut line = Line::new(points, "#777777");
                line.width_pt = 0.55;
                panel.push(Layer::Line(line));
            }
            let mut zero = Line::new(vec![[0., 0.], [90., 0.]], "#000000");
            zero.width_pt = 0.7;
            panel.push(Layer::Line(zero));
        }
        f.panels.push(panel);
    }
    f.heading(
        if hourly {
            "300 kHz measured angular scattering profile"
        } else {
            "Measured angular scattering profile"
        },
        Some(if hourly {
            "2026-11-26 18:00–18:30 UTC; measured power and smooth fit"
        } else {
            "The light local smoothing; measured limb falloff retained; no imposed limb tail"
        }),
    )?;
    f.labels.push(Label::new(
        if hourly {
            "Native 300 kHz echoes; smooth empirical fit; no analytic limb tail"
        } else {
            "Eight held-out Doppler sectors; residuals include real regional backscatter variations"
        },
        110.,
        124.,
    ));
    f.save(dir.join("scattering-envelope.png"))?;
    Ok(())
}
