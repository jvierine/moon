//! Polar equal-area locations of the coarse terrain candidates and the published subpolar sites.
use anyhow::{ensure, Result};
use rustplotlib::*;
#[path = "../../viewer/globe/src/shadow_sites.rs"]
mod catalogue;
fn point(lon: f64, lat: f64) -> [f64; 2] {
    let radius = 2. * 1737.4 * ((90. - lat.abs()).to_radians() / 2.).sin();
    let (a, b) = lon.to_radians().sin_cos();
    [radius * a, -lat.signum() * radius * b]
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a.len() == 3, "plot-shadow-search CERT_H5 FIGURE");
    let h = hdf5::File::open(&a[1])?;
    let rows = h
        .dataset("lon_lat_min_visible_declination_deg_certified")?
        .read_raw::<f64>()?;
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 9.,
    });
    fig.height_mm = 99.;
    for (k, sign) in [1., -1.].iter().enumerate() {
        let left = 16. + 86. * k as f64;
        let mut p = Panel::new(
            Rect::new(left, 10., 65., 65.),
            Axes::new(
                [-1600., 1600.],
                [-1600., 1600.],
                "Polar east (km)",
                if k == 0 { "Polar y (km)" } else { "" },
            ),
        );
        for lat in [45., 58., 65.] {
            let mut l = Line::new(
                (0..=360).map(|j| point(j as f64, sign * lat)).collect(),
                "#b3b5b5",
            );
            l.width_pt = 0.5;
            p.push(Layer::Line(l));
        }
        let unknown: Vec<_> = rows
            .chunks_exact(4)
            .filter(|r| r[1] * sign > 0. && r[3] == 0.)
            .map(|r| point(r[0], r[1]))
            .collect();
        p.markers(
            &mut fig,
            &unknown,
            &MarkerStyle {
                shape: MarkerShape::Circle,
                size_pt: 1.0,
                color: [0.13, 0.43, 0.50],
            },
        )?;
        let sites: Vec<_> = catalogue::SITES
            .iter()
            .filter(|r| r.1 * sign > 0.)
            .map(|r| point(r.0, r.1))
            .collect();
        p.markers(
            &mut fig,
            &sites,
            &MarkerStyle {
                shape: MarkerShape::Diamond,
                size_pt: 2.8,
                color: [0.81, 0.39, 0.04],
            },
        )?;
        fig.panels.push(p);
        fig.labels.push(Label::new(
            if k == 0 {
                "Northern hemisphere"
            } else {
                "Southern hemisphere"
            },
            left + 32.5,
            4.,
        ));
    }
    fig.save(&a[2])?;
    Ok(())
}
