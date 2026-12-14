//! Plot the incidence dependence of the FAST to Arecibo–GBT transfer.
use anyhow::{ensure, Result};
use rustplotlib::*;
use std::path::Path;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 3,
        "usage: plot-fast-pds-anchor COMPARISON_DIR OUTPUT"
    );
    let root = Path::new(&args[1]);
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 262.,
        font_pt: 9.,
    });
    fig.height_mm = 90.;
    let regions = [
        ("fara", "Faraday", "#007089"),
        ("jura", "Montes Jura", "#9e4c12"),
        ("cris", "Mare Crisium", "#672374"),
    ];
    for (i, (channel, label)) in [("oc", "OC"), ("sc", "SC"), ("cpr", "CPR")]
        .into_iter()
        .enumerate()
    {
        let mut datasets = Vec::new();
        for (key, _, _) in regions {
            let h = hdf5::File::open(root.join(format!("pds-{key}-check-{channel}.h5")))?;
            let d = h.dataset("tile_comparison")?;
            ensure!(d.shape().len() == 2 && d.shape()[1] == 6);
            let v = d.read_raw::<f64>()?;
            let mut bins = Vec::new();
            for start in [25., 30., 35., 40., 45., 50., 55., 60., 65.] {
                let mut values: Vec<_> = v
                    .chunks_exact(6)
                    .filter(|b| (start..start + 5.).contains(&b[4]))
                    .map(|b| 10. * (b[3] / b[2]).log10())
                    .collect();
                if values.len() >= 15 {
                    values.sort_by(f64::total_cmp);
                    bins.push([start + 2.5, values[values.len() / 2]]);
                }
            }
            datasets.push(bins);
        }
        let values = datasets.iter().flatten().map(|p| p[1]);
        let lo = values.clone().fold(f64::INFINITY, f64::min).floor() - 1.;
        let hi = values.fold(f64::NEG_INFINITY, f64::max).ceil() + 1.;
        ensure!(lo.is_finite() && hi.is_finite());
        let mut panel = Panel::new(
            Rect::new(19. + 84. * i as f64, 8., 70., 60.),
            Axes::new(
                [25., 70.],
                [lo, hi],
                "Reference incidence (degrees)",
                "PDS / FAST (dB)",
            ),
        );
        for ((_, _, colour), points) in regions.into_iter().zip(datasets) {
            if points.len() >= 2 {
                let mut l = Line::new(points, colour);
                l.width_pt = 1.6;
                panel.push(Layer::Line(l));
            }
        }
        if i == 2 {
            panel.legend = Some(Legend::new(
                regions
                    .into_iter()
                    .map(|(_, n, c)| LegendEntry::line(n, c))
                    .collect(),
            ));
        }
        fig.labels
            .push(Label::new(label, 54. + 84. * i as f64, 80.));
        fig.panels.push(panel);
    }
    fig.save(&args[2])?;
    Ok(())
}
