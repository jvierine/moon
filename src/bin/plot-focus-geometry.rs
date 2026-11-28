use anyhow::Result;
use lunar_sar::{cheby::*, *};
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]).join("focused-hour");
    let h = hdf5::File::open(dir.join("geometry.h5"))?;
    let coefficients = read_vec(&h, "point_delay_coefficients")?;
    let indices = [6520, 81 * 161 + 6520];
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 201.;
    f.raster_dpi = 160.;
    for k in 0..3 {
        let mut curves = vec![];
        for pi in indices {
            let c = &coefficients[pi * 13..(pi + 1) * 13];
            let d0 = eval(c, 0.);
            let slope = (eval(c, 0.0001) - eval(c, -0.0001)) / 0.0002;
            let values: Vec<_> = (0..361)
                .map(|i| {
                    let q = -1. + i as f64 / 180.;
                    let d = eval(c, q);
                    let y = match k {
                        0 => (d - d0) * LIGHT / 2. * 1000.,
                        1 => -440e6 * (eval(c, q + 0.5 / 1800.) - eval(c, q - 0.5 / 1800.)),
                        _ => 440e6 * (d - d0 - slope * q),
                    };
                    [19.5 + q * 0.5, y]
                })
                .collect();
            curves.push(values);
        }
        let lo = curves
            .iter()
            .flatten()
            .map(|p| p[1])
            .fold(f64::INFINITY, f64::min);
        let hi = curves
            .iter()
            .flatten()
            .map(|p| p[1])
            .fold(f64::NEG_INFINITY, f64::max);
        let pad = (hi - lo).max(1e-6) * 0.1;
        let mut ax = Axes::new(
            [19., 20.],
            [lo - pad, hi + pad],
            if k == 2 { "UTC, 27 November 2026" } else { "" },
            [
                "Range migration from midpoint (m)",
                "Doppler relative to Moon centre (Hz)",
                "Phase curvature beyond linear (cycles)",
            ][k],
        );
        ax.xticks = vec![19., 19.25, 19.5, 19.75, 20.];
        ax.xticklabels = Some(
            ["19:00", "19:15", "19:30", "19:45", "20:00"]
                .iter()
                .map(|v| v.to_string())
                .collect(),
        );
        let mut panel = Panel::new(Rect::new(29., 24. + k as f64 * 55., 180., 39.), ax);
        for (i, points) in curves.into_iter().enumerate() {
            panel.plot(
                points,
                if i == 0 {
                    "Northern target"
                } else {
                    "Southern target"
                },
            );
        }
        f.panels.push(panel);
    }
    f.heading(
        "One-hour near-limb focusing geometry",
        Some("Northern and southern target patches near zero Doppler; spherical surface"),
    )?;
    f.save(dir.join("migration.png"))?;
    Ok(())
}
