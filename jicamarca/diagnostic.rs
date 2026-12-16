use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("smooth-screen.h5")?;
    let sq = hdf5::File::open("squint-model.h5")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 246.,
        font_pt: 11.,
    });
    f.width_mm = 246.;
    f.height_mm = 162.;
    f.raster_dpi = 170.;
    let color = || {
        ColorMap::listed(
            (0..257)
                .map(|j| {
                    let x = j as f64 / 128. - 1.;
                    if x < 0. {
                        [1. + x, 1. + 0.64 * x, 1. + 0.38 * x]
                    } else {
                        [1. - 0.2 * x, 1. - 0.8 * x, 1. - 0.89 * x]
                    }
                })
                .collect(),
        )
    };
    for (row, (lim, unit)) in [(0.6, "Residual phase (rad)"), (10., "Phase difference (°)")]
        .into_iter()
        .enumerate()
    {
        let id = f.scale(Scale::new([-lim, lim], Normalization::Linear, color()?)?);
        for (col, (side, l, lab)) in [("west", -80, "80° W"), ("east", 70, "70° E")]
            .into_iter()
            .enumerate()
        {
            let mut data = vec![];
            let (n, lo, hi, text) = if row == 0 {
                for j in -7..=7 {
                    data.extend(
                        h.dataset(&format!("gentle/W{l}_{}", j * 6))?
                            .read_raw::<f64>()?,
                    );
                }
                (51, -45., 45., "Latitude (°N)")
            } else {
                data = sq
                    .dataset(&format!("{side}_dynamic"))?
                    .read_raw::<f64>()?
                    .into_iter()
                    .map(|a| a.to_degrees())
                    .collect();
                (17, 290., 1370., "Range gate")
            };
            let mut ax = Axes::new(
                [-2.47, 18.745],
                [lo, hi],
                if row == 1 {
                    "Minutes from 00:00 UTC"
                } else {
                    ""
                },
                text,
            );
            ax.xticks = vec![0., 4., 8., 12., 16.];
            ax.yticks = if row == 0 {
                vec![-36., -18., 0., 18., 36.]
            } else {
                vec![400., 700., 1000., 1300.]
            };
            ax.show_y_axis = col == 0;
            let left = 21. + col as f64 * 96.;
            let top = 14. + row as f64 * 74.;
            let mut p = Panel::new(Rect::new(left, top, 91., 55.), ax);
            let ny = data.len() / n;
            println!(
                "{side} {row} {:.3} {:.3}",
                data.iter().copied().fold(100., f64::min),
                data.iter().copied().fold(-100., f64::max)
            );
            p.pcolormesh(
                (0..=n)
                    .map(|i| -2.47 + 21.216 * i as f64 / n as f64)
                    .collect::<Vec<_>>(),
                (0..=ny)
                    .map(|i| lo + (hi - lo) * i as f64 / ny as f64)
                    .collect::<Vec<_>>(),
                data,
                id,
            )?;
            p.labels.push(Label::new(
                if row == 0 {
                    format!("Screen correction at {lab}")
                } else {
                    format!("Interferometer residual · {side}")
                },
                left + 45.5,
                top - 5.,
            ));
            f.panels.push(p);
        }
        f.colorbars.push(Colorbar::new(
            Rect::new(212., 14. + 74. * row as f64, 4., 55.),
            id,
            unit,
            vec![-lim, 0., lim],
        ));
    }
    f.save("diagnostic.png")?;
    f.save("diagnostic.pdf")?;
    Ok(())
}
