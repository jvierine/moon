use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("result.h5")?;
    let axis = h.dataset("axis_km")?.read_raw::<f64>()?;
    let step = axis[1] - axis[0];
    let edges: Vec<_> = (0..=axis.len())
        .map(|i| axis[0] + step * (i as f64 - 0.5))
        .collect();
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 360.,
        font_pt: 11.,
    });
    fig.width_mm = 360.;
    fig.height_mm = 154.;
    fig.raster_dpi = 280.;
    for (j, (key, title)) in [
        ("polarized_db", "Polarized (relative dB)"),
        ("depolarized_db", "Depolarized (relative dB)"),
        ("ratio", "Depolarized / polarized"),
    ]
    .iter()
    .enumerate()
    {
        let a = h.dataset(key)?.read_raw::<f64>()?;
        let x = 17. + 115. * j as f64;
        let mut ax = Axes::new(
            [-1740., 1740.],
            [-1740., 1740.],
            "East (km)",
            if j == 0 { "North (km)" } else { "" },
        );
        ax.xticks = vec![-1500., -750., 0., 750., 1500.];
        ax.yticks = ax.xticks.clone();
        if j != 0 {
            ax.show_y_axis = false;
        }
        let mut p = Panel::new(Rect::new(x, 17., 99., 99.), ax);
        let col = if j == 2 {
            ColorMap::storm()
        } else {
            ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?
        };
        let id = fig.scale(Scale::new(
            if j == 2 { [0., 1.] } else { [-7., 7.] },
            Normalization::Linear,
            col,
        )?);
        p.pcolormesh(edges.clone(), edges.clone(), a, id)?;
        p.labels.push(Label::new(*title, x + 49.5, 12.));
        if j == 1 {
            p.labels.push(Label::new(
                "Jicamarca   ·   49.92 MHz   ·   22 October 2015   ·   00:00:26–00:16:45 UTC",
                x + 49.5,
                5.,
            ));
        }
        fig.panels.push(p);
        fig.colorbars.push(Colorbar::new(
            Rect::new(x + 100., 17., 2., 99.),
            id,
            "",
            if j == 2 {
                vec![0., 0.25, 0.5, 0.75, 1.]
            } else {
                vec![-6., -3., 0., 3., 6.]
            },
        ));
    }
    fig.save("jicamarca.png")?;
    fig.save("jicamarca.pdf")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 215.,
        font_pt: 11.,
    });
    f.width_mm = 215.;
    f.height_mm = 214.;
    f.raster_dpi = 320.;
    let m = ColorMap::storm();
    let mut lut = vec![];
    for j in 0..128 {
        let rgb = m.sample(j as f64 / 127.).map(|v| v as f64 / 255.);
        let l = 0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2];
        for i in 0..128 {
            let b = i as f64 / 127.;
            lut.push(rgb.map(|v| (b + 1.65 * b.min(1. - b) * (v - l)).clamp(0., 1.)));
        }
    }
    let ratio = h.dataset("ratio")?.read_raw::<f64>()?;
    let p = h.dataset("polarized_db")?.read_raw::<f64>()?;
    let a = p
        .iter()
        .zip(ratio.iter())
        .map(|(&b, &q)| {
            if b.is_finite() && q.is_finite() {
                (127. * q.clamp(0., 1.)).round() * 128.
                    + (127. * ((b + 8.) / 16.).clamp(0., 1.)).round()
                    + 0.5
            } else {
                f64::NAN
            }
        })
        .collect();
    let id = f.scale(Scale::new(
        [0., 16384.],
        Normalization::Linear,
        ColorMap::listed(lut)?,
    )?);
    let mut ax = Axes::new([-1740., 1740.], [-1740., 1740.], "East (km)", "North (km)");
    ax.xticks = (-3..=3).map(|a| a as f64 * 500.).collect();
    ax.yticks = ax.xticks.clone();
    let mut p = Panel::new(Rect::new(18., 18., 171., 171.), ax);
    p.pcolormesh(edges.clone(), edges.clone(), a, id)?;
    p.labels.push(Label::new(
        "Jicamarca lunar radar   ·   49.92 MHz   ·   22 October 2015",
        103.,
        5.,
    ));
    p.labels.push(Label::new(
        "Depolarized / polarized ratio over polarized power",
        103.,
        12.5,
    ));
    f.panels.push(p);
    for j in 0..2 {
        let (scale, ticks) = if j == 0 {
            (
                Scale::new([0., 1.], Normalization::Linear, m.clone())?,
                vec![0., 0.25, 0.5, 0.75, 1.],
            )
        } else {
            (
                Scale::new(
                    [-8., 8.],
                    Normalization::Linear,
                    ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
                )?,
                vec![-8., -4., 0., 4., 8.],
            )
        };
        let id = f.scale(scale);
        f.colorbars.push(Colorbar::new(
            Rect::new(192., 18. + j as f64 * 90., 3., 74.),
            id,
            if j == 0 { "Ratio" } else { "dB" },
            ticks,
        ));
    }
    f.save("polarimetry.png")?;
    f.save("polarimetry.pdf")?;
    let mut patches = Figure::new(IntendedUse::Custom {
        width_mm: 305.,
        font_pt: 11.,
    });
    patches.width_mm = 315.;
    patches.height_mm = 213.;
    patches.raster_dpi = 220.;
    let id = patches.scale(Scale::new(
        [-9., 15.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    for (r, key) in ["polarized_db", "depolarized_db"].iter().enumerate() {
        let data = h.dataset(key)?.read_raw::<f64>()?;
        for (c, (name, cx, cy)) in [
            ("Copernicus", -410., 434.),
            ("Tycho", -113., -1078.),
            ("Pythagoras", -648., 1586.),
        ]
        .iter()
        .enumerate()
        {
            let n = axis.len();
            let ix = ((cx - axis[0]) / step).round() as usize - 95;
            let iy = ((cy - axis[0]) / step).round() as isize - 95;
            let mut a = vec![];
            for row in iy..iy + 191 {
                if row >= n as isize {
                    a.extend(vec![f64::NAN; 191]);
                } else {
                    let i = row as usize * n + ix;
                    a.extend_from_slice(&data[i..i + 191]);
                }
            }
            let mut ax = Axes::new(
                [-300., 300.],
                [-300., 300.],
                if r == 1 { "East (km)" } else { "" },
                if c == 0 { "North (km)" } else { "" },
            );
            ax.xticks = vec![-200., 0., 200.];
            ax.yticks = ax.xticks.clone();
            if c > 0 {
                ax.show_y_axis = false;
            }
            if r == 0 {
                ax.show_x_axis = false;
            }
            let x = 18. + c as f64 * 89.;
            let y = 13. + r as f64 * 93.;
            let mut p = Panel::new(Rect::new(x, y, 84., 84.), ax);
            let xe = edges[ix..ix + 192].iter().map(|v| v - cx).collect();
            let ye = (iy..iy + 192)
                .map(|j| edges[0] + j as f64 * step - cy)
                .collect();
            p.pcolormesh(xe, ye, a, id)?;
            p.labels.push(Label::new(
                format!(
                    "{}  ·  {}",
                    name,
                    if r == 0 { "Polarized" } else { "Depolarized" }
                ),
                x + 42.,
                y - 4.,
            ));
            patches.panels.push(p);
        }
    }
    patches.colorbars.push(Colorbar::new(
        Rect::new(283., 13., 3., 177.),
        id,
        "Relative power (dB)",
        vec![-9., -6., -3., 0., 3., 6., 9., 12., 15.],
    ));
    patches.save("patches.png")?;
    patches.save("patches.pdf")?;
    Ok(())
}
