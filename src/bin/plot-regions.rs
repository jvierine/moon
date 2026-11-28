use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn edges(start: f64, step: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| start - step / 2. + i as f64 * step)
        .collect()
}
fn image(
    panel: &mut Panel,
    data: &[f64],
    x: &[f64],
    y: &[f64],
    scale: usize,
    reference: f64,
) -> Result<()> {
    panel.push(Layer::Pcolormesh(Field::new(
        x.to_vec(),
        y.to_vec(),
        data.iter()
            .map(|p| {
                if *p > 0. {
                    10. * (p / reference).log10()
                } else {
                    f64::NEG_INFINITY
                }
            })
            .collect(),
        scale,
    )?));
    Ok(())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    let h = hdf5::File::open(dir.join("patches.h5"))?;
    let extent = read_vec(&h, "utc_extent_s")?;
    let minutes = (extent[1] - extent[0]) / 60.;
    let incidence = read_vec(&h, "centre_incidence_deg")?[0];
    let az = read_vec(&h, "centre_azimuth_deg")?[0];
    let shape = if h.link_exists("patch_shape") {
        read_vec(&h, "patch_shape")?
    } else {
        vec![2., 809., 809.]
    };
    let ny = shape[1] as usize;
    let nx = shape[2] as usize;
    let n = nx * ny;
    let gx = if h.link_exists("patch_x_grid_km") {
        read_vec(&h, "patch_x_grid_km")?
    } else {
        read_vec(&h, "output_grid_km")?
    };
    let gy = if h.link_exists("patch_y_grid_km") {
        read_vec(&h, "patch_y_grid_km")?
    } else {
        gx.clone()
    };
    let x = edges(gx[0], gx[1], nx);
    let y = edges(gy[0], gy[1], ny);
    let p = read_vec(&h, "focused_power")?;
    let linear = read_vec(&h, "curvature_uncorrected_power")?;
    let psf = read_vec(&h, "unit_source_response_power")?;
    let linpsf = read_vec(&h, "curvature_uncorrected_unit_source_power")?;
    let reference = p
        .iter()
        .chain(&linear)
        .copied()
        .filter(|v| v.is_finite())
        .fold(0f64, f64::max);
    let subtitle = format!(
        "{} to {}; {:.0} min; 202 km by 202 km",
        stamp(extent[0]),
        stamp(extent[1]),
        minutes
    );
    for b in 0..2 {
        let name = if b == 0 { "north" } else { "south" };
        let label = if b == 0 { "Northern" } else { "Southern" };
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 252.;
        f.raster_dpi = 150.;
        let sc = f.scale(Scale::new(
            [-35., 0.],
            Normalization::Linear,
            lunar_sar::power_colormap(),
        )?);
        let mut panel = Panel::new(
            Rect::new(26., 24., 180., 180.),
            Axes::new(
                [-101., 101.],
                [-101., 101.],
                "Surface tangent x (km)",
                "Toward lunar limb (km)",
            ),
        );
        image(&mut panel, &p[b * n..(b + 1) * n], &x, &y, sc, reference)?;
        f.panels.push(panel);
        let mut bar = Colorbar::new(
            Rect::new(26., 224., 180., 2.),
            sc,
            "Power relative to shared comparison peak (dB)",
            vec![-35., -20., 0.],
        );
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.heading(
            format!("{label} patch: {:.0}-minute backprojection", minutes),
            Some(&subtitle),
        )?;
        f.labels.push(Label::new(
            format!(
                "Incidence {:.0} degrees; azimuth {az:+.0} degrees; sphere, no DEM or autofocus",
                incidence
            ),
            110.,
            247.,
        ));
        f.save(dir.join(format!("{name}.png")))?;
    }
    for synthetic in [false, true] {
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 245.;
        f.raster_dpi = 150.;
        let sc = f.scale(Scale::new(
            [if synthetic { -50. } else { -35. }, 0.],
            Normalization::Linear,
            lunar_sar::power_colormap(),
        )?);
        for row in 0..2 {
            for b in 0..2 {
                let label = if b == 0 { "North" } else { "South" };
                let mode = if synthetic {
                    if row == 0 {
                        "north source"
                    } else {
                        "south source"
                    }
                } else {
                    if row == 0 {
                        "linear phase"
                    } else {
                        "full phase"
                    }
                };
                let mut panel = Panel::new(
                    Rect::new(25. + b as f64 * 98., 24. + row as f64 * 101., 82., 82.),
                    Axes::new(
                        [-101., 101.],
                        [-101., 101.],
                        format!("{label}: {mode}; x (km)"),
                        if b == 0 { "Toward limb (km)" } else { "" },
                    ),
                );
                let values: Vec<_> = if synthetic {
                    (0..n).map(|j| psf[(b * n + j) * 2 + row]).collect()
                } else if row == 0 {
                    linear[b * n..(b + 1) * n].to_vec()
                } else {
                    p[b * n..(b + 1) * n].to_vec()
                };
                image(
                    &mut panel,
                    &values,
                    &x,
                    &y,
                    sc,
                    if synthetic { 1. } else { reference },
                )?;
                f.panels.push(panel);
            }
        }
        let mut bar = Colorbar::new(
            Rect::new(25., 229., 180., 2.),
            sc,
            if synthetic {
                "Unit-source response power (dB)"
            } else {
                "Power relative to shared comparison peak (dB)"
            },
            if synthetic {
                vec![-50., -25., 0.]
            } else {
                vec![-35., -20., 0.]
            },
        );
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.heading(if synthetic{"Same source, two branch responses"}else{"Effect of nonlinear carrier-phase correction"},Some(&format!("{minutes:.0}-minute aperture; both comparisons use the same per-point range tracking")))?;
        f.save(dir.join(if synthetic {
            "branch-responses.png"
        } else {
            "curvature-comparison.png"
        }))?;
    }
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 135.;
    f.raster_dpi = 150.;
    let sc = f.scale(Scale::new(
        [-40., 0.],
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?);
    for b in 0..2 {
        let mut panel = Panel::new(
            Rect::new(25. + b as f64 * 98., 24., 82., 82.),
            Axes::new(
                [-4., 4.],
                [-4., 4.],
                if b == 0 {
                    "North point response: x (km)"
                } else {
                    "South point response: x (km)"
                },
                if b == 0 { "Toward limb (km)" } else { "" },
            ),
        );
        let values: Vec<_> = (0..n).map(|j| psf[(b * n + j) * 2 + b]).collect();
        image(&mut panel, &values, &x, &y, sc, 1.)?;
        f.panels.push(panel);
    }
    let mut bar = Colorbar::new(
        Rect::new(25., 122., 180., 2.),
        sc,
        "Predicted unit-source power (dB)",
        vec![-40., -20., 0.],
    );
    bar.horizontal = true;
    f.colorbars.push(bar);
    f.heading(
        "On-axis point-response detail",
        Some(&format!(
            "{minutes:.0}-minute aperture; detail from the full 202 km patches"
        )),
    )?;
    f.save(dir.join("point-response-detail.png"))?;
    let center = (ny / 2) * nx + nx / 2;
    for b in 0..2 {
        let own = psf[(b * n + center) * 2 + b];
        let wrong = (0..n)
            .map(|j| psf[((1 - b) * n + j) * 2 + b])
            .fold(0f64, f64::max);
        let base = (0..n).map(|j| linpsf[b * n + j]).fold(0f64, f64::max);
        println!("branch {b}: unit-source centre {own:.9}, opposite patch max {:.3} dB, curvature-uncorrected source max {:.3} dB",10.*wrong.log10(),10.*base.log10());
    }
    Ok(())
}
