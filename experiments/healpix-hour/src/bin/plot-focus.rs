use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    if a.get(2).map(String::as_str) != Some("--maps-only") {
        profile(dir)?;
    }
    if a.get(2).map(String::as_str) != Some("--profile-only")
        && dir.join("focused-maps.h5").exists()
    {
        maps(dir)?;
    }
    Ok(())
}
fn profile(dir: &Path) -> Result<()> {
    let h = hdf5::File::open(dir.join("decoded-profile.h5"))?;
    let r = read_vec(&h, "range_from_leading_edge_km")?;
    let p = read_vec(&h, "power")?;
    let noise = read_vec(&h, "noise_power")?[0];
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 110.;
    f.raster_dpi = 180.;
    let mut ax = Axes::new(
        [-100., 2200.],
        [-3., 50.],
        "Slant range beyond predicted lunar leading edge (km)",
        "Decoded power / background (dB)",
    );
    ax.yticks = vec![0., 10., 20., 30., 40., 50.];
    let mut panel = Panel::new(Rect::new(25., 22., 185., 68.), ax);
    panel.push(Layer::Line(Line::new(
        r.iter()
            .zip(&p)
            .map(|(r, p)| [*r, 10. * (p / noise).log10()])
            .collect(),
        "#166ca0",
    )));
    for (x, c) in [(0., "#333333"), (1733., "#d77416")] {
        panel.push(Layer::Line(Line::new(vec![[x, -3.], [x, 50.]], c)));
    }
    f.panels.push(panel);
    f.heading(
        "Decoded lunar power: 27 November 2026, 19:30 UTC",
        Some("4 s integration; 4 MHz LFM; 50 m power bins"),
    )?;
    f.labels.push(Label::new(
        "Black: predicted leading edge; orange: spherical limb",
        110.,
        105.,
    ));
    f.save(dir.join("decoded-profile.png"))?;
    println!("Rendered decoded profile");
    Ok(())
}
fn add_map(
    f: &mut Figure,
    power: &[f64],
    sc: usize,
    rect: Rect,
    time: Option<String>,
    half: f64,
) -> Result<()> {
    let mut ax = Axes::new(
        [-half, half],
        [-half, half],
        "Along-Doppler surface offset (km)",
        "Outward surface offset (km)",
    );
    ax.xticks = vec![-half, -half / 2., 0., half / 2., half];
    ax.yticks = ax.xticks.clone();
    let mut panel = Panel::new(rect, ax);
    panel.push(Layer::Pcolormesh(Field::new(
        (0..=81)
            .map(|i| -half + (i as f64 - 0.5) * 2. * half / 80.)
            .collect(),
        (0..=161)
            .map(|i| -half + (i as f64 - 0.5) * 2. * half / 160.)
            .collect(),
        power.to_vec(),
        sc,
    )?));
    if let Some(t) = time {
        let mut l = Label::new(t, rect.x + rect.width / 2., rect.y + 4.);
        l.background = Some("#ffffff".into());
        panel.labels.push(l);
    }
    f.panels.push(panel);
    Ok(())
}
fn maps(dir: &Path) -> Result<()> {
    let h = hdf5::File::open(dir.join("focused-maps.h5"))?;
    let raw = read_vec(&h, "focused_power")?;
    let noise = read_vec(&h, "noise_power")?[0];
    let p: Vec<_> = raw.iter().map(|v| 10. * (v / noise).log10()).collect();
    let np = 81 * 161;
    let half = read_vec(&h, "patch_x_km")?
        .iter()
        .map(|v| v.abs())
        .fold(0., f64::max);
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 135.;
    f.raster_dpi = 180.;
    let sc = f.scale(Scale::new(
        [-5., 25.],
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    for hemi in 0..2 {
        add_map(
            &mut f,
            &p[hemi * np..(hemi + 1) * np],
            sc,
            Rect::new(25. + hemi as f64 * 107., 23., 78., 78.),
            None,
            half,
        )?;
    }
    let mut bar = Colorbar::new(
        Rect::new(25., 118., 185., 2.),
        sc,
        "Focused power / estimated noise (dB)",
        vec![-5., 5., 15., 25.],
    );
    bar.horizontal = true;
    f.colorbars.push(bar);
    f.heading(
        "Northern branch (left) and southern branch (right)",
        Some("Phase-focused limb patches: 19:00–20:00 UTC, 27 November 2026"),
    )?;
    f.save(dir.join("focused-hour.png"))?;
    for hemi in 0..2 {
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 340.;
        f.raster_dpi = 160.;
        let sc = f.scale(Scale::new(
            [-5., 25.],
            Normalization::Linear,
            ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
        )?);
        for j in 0..6 {
            let lo = 19 * 60 + j * 10;
            let hi = lo + 10;
            add_map(
                &mut f,
                &p[((j + 1) * 2 + hemi) * np..((j + 1) * 2 + hemi + 1) * np],
                sc,
                Rect::new(
                    25. + (j % 2) as f64 * 107.,
                    23. + (j / 2) as f64 * 100.,
                    78.,
                    78.,
                ),
                Some(format!(
                    "{:02}:{:02}–{:02}:{:02} UTC",
                    lo / 60,
                    lo % 60,
                    hi / 60,
                    hi % 60
                )),
                half,
            )?;
        }
        let mut bar = Colorbar::new(
            Rect::new(25., 320., 185., 2.),
            sc,
            "Focused power / estimated noise (dB)",
            vec![-5., 5., 15., 25.],
        );
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.heading(
            if hemi == 0 {
                "Northern branch: six focused ten-minute subapertures"
            } else {
                "Southern branch: six focused ten-minute subapertures"
            },
            Some("27 November 2026; identical surface grid and colour scale"),
        )?;
        f.save(dir.join(if hemi == 0 {
            "subapertures-north.png"
        } else {
            "subapertures-south.png"
        }))?;
    }
    println!("Rendered focused hour and all six subapertures per branch");
    Ok(())
}
