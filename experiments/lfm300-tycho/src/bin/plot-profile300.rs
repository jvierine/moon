use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let x = read_vec(&h, "range_from_predicted_leading_edge_km")?;
    let p = read_vec(&h, "decoded_power")?;
    let mut off: Vec<_> = x
        .iter()
        .zip(&p)
        .filter(|(r, v)| **r > 2000. && **r < 2200. && v.is_finite())
        .map(|(_, v)| *v)
        .collect();
    off.sort_by(f64::total_cmp);
    ensure!(!off.is_empty());
    let n = off[off.len() / 2];
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 180.;
    f.height_mm = 100.;
    f.raster_dpi = 180.;
    let mut ax = Axes::new(
        [-250., 2250.],
        [
            -5.,
            (10. * (p
                .iter()
                .copied()
                .filter(|v| v.is_finite())
                .fold(0f64, f64::max)
                / n)
                .log10()
                / 10.)
                .ceil()
                * 10.,
        ],
        "Range beyond predicted lunar leading edge (km)",
        "Decoded power / noise (dB)",
    );
    ax.xticks = vec![0., 500., 1000., 1500., 2000.];
    let mut panel = Panel::new(Rect::new(25., 17., 145., 60.), ax);
    panel.push(Layer::Line(Line::new(
        x.iter()
            .zip(&p)
            .filter(|(_, v)| v.is_finite() && **v > 0.)
            .map(|(x, y)| [*x, 10. * (y / n).log10()])
            .collect(),
        "#000000",
    )));
    panel.push(Layer::Line(Line::new(
        vec![[-250., 0.], [2250., 0.]],
        "#aaaaaa",
    )));
    f.panels.push(panel);
    f.labels.push(Label::new(
        "300 kHz LFM: decoded lunar range profile",
        95.,
        5.,
    ));
    f.labels.push(Label::new(
        "26 November 2026, 18:00–18:30 UTC; native bandwidth; mean detected power",
        95.,
        11.,
    ));
    f.save(Path::new(&a[2]))?;
    Ok(())
}
