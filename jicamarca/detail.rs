use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("detail.h5")?;
    let e: Vec<_> = (0..602).map(|i| i as f64 - 300.5).collect();
    for (file, keys) in [
        (
            "focused",
            vec![
                ("polarized_db", "Polarized"),
                ("depolarized_db", "Depolarized"),
            ],
        ),
        (
            "comparison",
            vec![
                ("smooth_depolarized_db", "19.7 km FWHM"),
                ("prior_depolarized_db", "Linear · 5.3 km FWHM"),
                ("depolarized_db", "Sinc + autofocus · 5.3 km FWHM"),
            ],
        ),
        (
            "archive",
            vec![
                ("archive_db", "2015 archive"),
                ("depolarized_db", "New depolarized"),
            ],
        ),
    ] {
        let mut f = Figure::new(IntendedUse::Custom {
            width_mm: 312.,
            font_pt: 11.,
        });
        f.width_mm = 312.;
        f.height_mm = 23. + 93. * keys.len() as f64;
        f.raster_dpi = 230.;
        let id = f.scale(Scale::new(
            [-9., 15.],
            Normalization::Linear,
            ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
        )?);
        for (r, (key, title)) in keys.iter().enumerate() {
            for (c, name) in ["Copernicus", "Tycho", "Pythagoras"].iter().enumerate() {
                let a = h.dataset(&format!("{}/{}", name, key))?.read_raw::<f64>()?;
                let mut ax = Axes::new(
                    [-300., 300.],
                    [-300., 300.],
                    if r + 1 == keys.len() { "East (km)" } else { "" },
                    if c == 0 { "North (km)" } else { "" },
                );
                ax.xticks = vec![-200., 0., 200.];
                ax.yticks = ax.xticks.clone();
                ax.show_x_axis = r + 1 == keys.len();
                ax.show_y_axis = c == 0;
                let x = 18. + 89. * c as f64;
                let y = 12. + 93. * r as f64;
                let mut p = Panel::new(Rect::new(x, y, 84., 84.), ax);
                p.pcolormesh(e.clone(), e.clone(), a, id)?;
                p.labels.push(Label::new(
                    format!("{}  ·  {}", name, title),
                    x + 42.,
                    y - 4.,
                ));
                f.panels.push(p);
            }
        }
        f.colorbars.push(Colorbar::new(
            Rect::new(284., 12., 3., 93. * keys.len() as f64 - 9.),
            id,
            "Relative power (dB)",
            vec![-9., -6., -3., 0., 3., 6., 9., 12., 15.],
        ));
        f.save(&format!("{}.pdf", file))?;
        f.save(&format!("{}.png", file))?;
    }
    Ok(())
}
