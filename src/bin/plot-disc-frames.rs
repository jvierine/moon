//! Render disc-looks products as animation frames.
//!
//! plot-disc-frames IN_DIR OUT_DIR [--range-db LO HI]
//!
//! Each look-NNN.h5 becomes OUT_DIR/look-NNN.png: the radar power ratio (dB, grayscale, black
//! low) on the orthographic disc, with the limb and the rims of reference craters drawn from
//! their catalogue positions and radii projected into the same view. The radar image carries no
//! registration shift, so the rims test the geometry directly.
use anyhow::{ensure, Result};
use lunar_sar::{power_colormap, read_vec};
use rustplotlib::*;

const R: f64 = 1737.4;
// Name, longitude (deg E), latitude (deg), rim radius (km).
const CRATERS: [(&str, f64, f64, f64); 7] = [
    ("Tycho", -11.36, -43.31, 42.),
    ("Copernicus", -20.08, 9.62, 47.),
    ("Plato", -9.38, 51.62, 51.),
    ("Aristarchus", -47.49, 23.73, 20.),
    ("Langrenus", 61.04, -8.86, 66.),
    ("Petavius", 60.40, -25.10, 90.),
    ("Clavius", -14.10, -58.40, 112.),
];

fn iono_note(h: &hdf5::File) -> &'static str {
    if read_vec(h, "phase_correction_applied").ok().and_then(|v| v.first().copied()).unwrap_or(0.) > 0.5 {
        "ionospheric phase estimate applied"
    } else {
        "no ionospheric correction"
    }
}

fn stamp(t: f64) -> String {
    chrono::DateTime::from_timestamp(t.floor() as i64, 0).map(|d| d.format("%Y-%m-%d %H:%M:%S").to_string()).unwrap_or_default()
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let range = a.iter().position(|v| v == "--range-db").map(|i| {
        let v: Vec<f64> = a.drain(i..i + 3).skip(1).map(|s| s.parse().unwrap()).collect();
        (v[0], v[1])
    });
    let (lo, hi) = range.unwrap_or((-3., 3.));
    ensure!(a.len() == 3, "usage: plot-disc-frames IN_DIR OUT_DIR [--range-db LO HI]");
    std::fs::create_dir_all(&a[2])?;
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("look-") && n.ends_with(".h5"))).collect();
    files.sort();
    for path in files {
        let h = hdf5::File::open(&path)?;
        let db: Vec<f64> = h.dataset("power_ratio_db")?.read_raw::<f32>()?.into_iter().map(|v| v as f64).collect();
        let (ex, ny) = (read_vec(&h, "east_km")?, read_vec(&h, "north_km")?);
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let (um, east, north) = (read_vec(&h, "view_mid")?, read_vec(&h, "east_axis")?, read_vec(&h, "north_axis")?);
        let step = ex[1] - ex[0];
        let edges = |x: &[f64]| (0..=x.len()).map(|i| x[0] + (i as f64 - 0.5) * step).collect::<Vec<_>>();
        let (xe, ye) = (edges(&ex), edges(&ny));
        let mut fig = Figure::new(IntendedUse::ArticleWide);
        fig.width_mm = 170.;
        fig.height_mm = 190.;
        fig.raster_dpi = 150.;
        let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
        let lim = 1800.;
        let mut ax = Axes::new([-lim, lim], [-lim, lim], "Lunar east in the plane of the sky (km)", "Lunar north in the plane of the sky (km)");
        ax.xticks = vec![-1500., -1000., -500., 0., 500., 1000., 1500.];
        ax.yticks = ax.xticks.clone();
        let mut panel = Panel::new(Rect::new(24., 26., 138., 138.), ax);
        let vals: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) } else { f64::NAN }).collect();
        panel.push(Layer::Pcolormesh(Field::new(xe, ye, vals, sc)?));
        let limb: Vec<[f64; 2]> = (0..=360).map(|i| {
            let t = (i as f64).to_radians();
            [R * t.cos(), R * t.sin()]
        }).collect();
        let mut l = Line::new(limb, "#7f7f7f");
        l.width_pt = 0.5;
        panel.push(Layer::Line(l));
        let dot3 = |x: [f64; 3], y: &[f64]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        for (_, lon, lat, rad) in CRATERS {
            let (lo_r, la_r) = (lon.to_radians(), lat.to_radians());
            let c = [la_r.cos() * lo_r.cos(), la_r.cos() * lo_r.sin(), la_r.sin()];
            if dot3(c, &um) <= 0.05 {
                continue;
            }
            // Rim: small circle of angular radius rad / R around c.
            let e1 = {
                let z = [0., 0., 1.];
                let v = [z[1] * c[2] - z[2] * c[1], z[2] * c[0] - z[0] * c[2], z[0] * c[1] - z[1] * c[0]];
                let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
                [v[0] / n, v[1] / n, v[2] / n]
            };
            let e2 = [c[1] * e1[2] - c[2] * e1[1], c[2] * e1[0] - c[0] * e1[2], c[0] * e1[1] - c[1] * e1[0]];
            let g = rad / R;
            let rim: Vec<[f64; 2]> = (0..=72).map(|i| {
                let t = (i as f64 * 5.).to_radians();
                let p: [f64; 3] = std::array::from_fn(|k| R * (g.cos() * c[k] + g.sin() * (t.cos() * e1[k] + t.sin() * e2[k])));
                [dot3(p, &east), dot3(p, &north)]
            }).collect();
            let mut l = Line::new(rim, "#e69f00");
            l.width_pt = 0.7;
            panel.push(Layer::Line(l));
        }
        fig.panels.push(panel);
        let mut bar = Colorbar::new(Rect::new(24., 176., 138., 2.), sc, "Radar power over the mean at the same delay (dB)".to_string(), (lo.ceil() as i32..=hi.floor() as i32).map(|v| v as f64).collect());
        bar.horizontal = true;
        fig.colorbars.push(bar);
        fig.heading(
            format!("{} to {} UTC", stamp(utc[0]), &stamp(utc[1])[11..]),
            Some(&format!("Unfocused delay-Doppler look mapped onto a sphere; {}; north and south mirror points share a value. Orange: catalogue crater rims", iono_note(&h))),
        )?;
        let name = path.file_stem().unwrap().to_string_lossy().to_string();
        fig.save(format!("{}/{name}.png", a[2]))?;
    }
    Ok(())
}
