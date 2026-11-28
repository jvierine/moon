use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]).join("patch-20m-200km");
    let h = hdf5::File::open(dir.join("focused-maps.h5"))?;
    let p = read_vec(&h, "focused_power")?;
    let shape = read_vec(&h, "patch_shape")?;
    let nx = shape[2] as usize;
    let ny = shape[1] as usize;
    let n = nx * ny;
    let lat = read_vec(&h, "latitude_deg")?;
    let lon = read_vec(&h, "longitude_east_deg")?;
    let max = p.iter().copied().fold(0f64, f64::max);
    for branch in 0..2 {
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 252.;
        f.raster_dpi = 160.;
        let sc = f.scale(Scale::new(
            [-35., 0.],
            Normalization::Linear,
            lunar_sar::power_colormap(),
        )?);
        let mut ax = Axes::new(
            [-101., 101.],
            [-101., 101.],
            "Along-Doppler tangent (km)",
            "Toward lunar limb (km)",
        );
        ax.xticks = vec![-100., -50., 0., 50., 100.];
        ax.yticks = ax.xticks.clone();
        let mut panel = Panel::new(Rect::new(26., 24., 180., 180.), ax);
        panel.push(Layer::Pcolormesh(Field::new(
            (0..=nx).map(|i| -101.5 + i as f64).collect(),
            (0..=ny).map(|i| -101.5 + i as f64).collect(),
            p[branch * n..(branch + 1) * n]
                .iter()
                .map(|v| {
                    if *v > 0. {
                        10. * (v / max).log10()
                    } else {
                        -100.
                    }
                })
                .collect(),
            sc,
        )?));
        f.panels.push(panel);
        let mut bar = Colorbar::new(
            Rect::new(26., 224., 180., 2.),
            sc,
            "Power relative to shared north/south peak (dB)",
            vec![-35., -20., 0.],
        );
        bar.horizontal = true;
        f.colorbars.push(bar);
        let centre = branch * n + n / 2;
        f.labels.push(Label::new(
            format!(
                "Centre: {:.2} N, {:.2} E; spherical surface, no terrain correction",
                lat[centre], lon[centre]
            ),
            110.,
            247.,
        ));
        f.heading(
            if branch == 0 {
                "Northern patch: 20-minute surface focus"
            } else {
                "Southern patch: 20-minute surface focus"
            },
            Some("19:20–19:40 UTC; 202 km by 202 km; 1 km output spacing"),
        )?;
        let stem = if branch == 0 {
            "north-20m"
        } else {
            "south-20m"
        };
        f.save(dir.join(format!("{stem}.png")))?;
        f.save(dir.join(format!("{stem}.jpg")))?;
    }
    Ok(())
}
