//! Display the effect of fractional delay and pulse noise weights on the same injected echo.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 4,
        "usage: plot-fast-spectral-check OCT18_H5 OCT20_H5 PNG"
    );
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 250.,
        font_pt: 9.,
    });
    fig.height_mm = 92.;
    let series = [
        ("nearest", "Integer delay", "#b34815"),
        (
            "pulse_noise_oc",
            "Fourier + per-pulse OC noise weight",
            "#6c7399",
        ),
        ("fourier", "Fourier delay", "#00796b"),
    ];
    for (i, (f, label)) in [(&a[1], "18 October 2022"), (&a[2], "20 October 2022")]
        .into_iter()
        .enumerate()
    {
        let h = hdf5::File::open(f)?;
        let freq = read_vec(&h, "doppler_hz")?;
        let mut panel = Panel::new(
            Rect::new(20. + 122. * i as f64, 12., 99., 55.),
            Axes::new(
                [0., 2.],
                [-150., -20.],
                "Doppler offset (Hz)",
                "Sideband power (dBc)",
            ),
        );
        for (k, _, c) in series {
            let p = read_vec(&h, &format!("{k}_relative_spectral_power"))?;
            let points = freq
                .iter()
                .zip(p)
                .filter(|(f, _)| **f > 0. && **f <= 2.)
                .map(|(f, x)| [*f, (10. * x.max(1e-20).log10()).max(-150.)])
                .collect();
            let mut l = Line::new(points, c);
            l.width_pt = 0.8;
            panel.push(Layer::Line(l));
        }
        if i == 0 {
            panel.legend = Some(Legend::new(
                series
                    .iter()
                    .map(|(_, l, c)| LegendEntry::line(*l, *c))
                    .collect(),
            ));
        }
        fig.labels
            .push(Label::new(label, 70. + 122. * i as f64, 4.));
        fig.panels.push(panel);
    }
    fig.save(&a[3])?;
    Ok(())
}
