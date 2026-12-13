//! Compare focused FAST powers and LROC WAC on the native patch grid.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 5,
        "usage: plot-fast-focus-check OC_PATCH SC_PATCH LROC_PATCH OUTPUT"
    );
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 263.,
        font_pt: 9.,
    });
    fig.height_mm = 110.;
    let radar = fig.scale(Scale::new(
        [-12., 8.],
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?);
    let optical = fig.scale(Scale::new(
        [0., 1.],
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?);
    for (i, (p, label)) in a[1..4].iter().zip(["OC", "SC", "LROC WAC"]).enumerate() {
        let h = hdf5::File::open(Path::new(p))?;
        let east = read_vec(&h, "east_km")?;
        let north = read_vec(&h, "north_km")?;
        let step = east[1] - east[0];
        let edges = |mut axis: Vec<f64>| {
            for v in &mut axis {
                *v -= 0.5 * step;
            }
            axis.push(axis.last().unwrap() + step);
            axis
        };
        let (x, y) = (edges(east), edges(north));
        let mut v = read_vec(
            &h,
            if i < 2 {
                "normalized_look_power"
            } else {
                "lroc_wac"
            },
        )?;
        ensure!(v.len() == (x.len() - 1) * (y.len() - 1));
        let mut s: Vec<_> = v
            .iter()
            .copied()
            .filter(|x| x.is_finite() && *x > 0.)
            .collect();
        ensure!(!s.is_empty());
        s.sort_by(f64::total_cmp);
        let n = s.len();
        let (l, r) = (s[n / 100], s[99 * n / 100]);
        for p in &mut v {
            if i < 2 {
                *p = (10. * (*p / s[n / 2]).log10()).clamp(-12., 8.)
            } else {
                *p = ((*p - l) / (r - l)).clamp(0., 1.)
            }
        }
        let left = 18. + 84. * i as f64;
        let mut panel = Panel::new(
            Rect::new(left, 10., 72., 72.),
            Axes::new(
                [x[0], *x.last().unwrap()],
                [y[0], *y.last().unwrap()],
                "East (km)",
                if i == 0 { "North (km)" } else { "" },
            ),
        );
        panel.push(Layer::Pcolormesh(Field::new(
            x,
            y,
            v,
            if i < 2 { radar } else { optical },
        )?));
        fig.panels.push(panel);
        fig.labels.push(Label::new(label, left + 36., 3.));
    }
    let mut bar = Colorbar::new(
        Rect::new(18., 97., 156., 2.),
        radar,
        "Focused power relative to each channel median (dB)",
        vec![-12., -8., -4., 0., 4., 8.],
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(&a[4])?;
    Ok(())
}
