//! Render the Moon-fixed north/south hemisphere maps of disc-looks products as animation frames.
//!
//! plot-hemisphere-maps IN_DIR OUT_DIR [--range-db LO HI] [--sector-focus]
//!
//! Each look-NNN.h5 becomes OUT_DIR/hemi-NNN.png with two panels on the same Lambert azimuthal
//! equal-area projection centred on 0 E 0 N: points north and south of the Doppler equator.
//! Values are echo power over noise minus one (dB, grayscale, black low), incoherently
//! integrated, unfocused; each point also carries its mirror point's echo. Thin grey lines are
//! a display-only graticule every 30 degrees (the data grid is equal-area). The display range
//! defaults to -2 to 31 dB, the range of the 30 November range-Doppler movie.
//!
//! --sector-focus renders sector-looks products instead (map_north_db, map_south_db: excess
//! power over noise per square kilometre). The display range defaults to the 1st to 99.8th
//! percentile of all frames, fixed for the whole movie.
use anyhow::{ensure, Result};
use lunar_sar::{power_colormap, read_vec};
use rustplotlib::*;

const R: f64 = 1737.4;

fn stamp(t: f64) -> String {
    chrono::DateTime::from_timestamp(t.floor() as i64, 0).map(|d| d.format("%Y-%m-%d %H:%M:%S").to_string()).unwrap_or_default()
}

/// Lambert azimuthal equal-area projection (km) of a point at lon, lat (degrees).
fn laea(lon: f64, lat: f64) -> Option<[f64; 2]> {
    let (l, p) = (lon.to_radians(), lat.to_radians());
    let cosc = p.cos() * l.cos();
    if cosc <= -0.2 {
        return None;
    }
    let k = (2. / (1. + cosc)).sqrt();
    Some([R * k * p.cos() * l.sin(), R * k * p.sin()])
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let range = a.iter().position(|v| v == "--range-db").map(|i| {
        let v: Vec<f64> = a.drain(i..i + 3).skip(1).map(|s| s.parse().unwrap()).collect();
        (v[0], v[1])
    });
    let sector = a.iter().position(|v| v == "--sector-focus").map(|i| a.remove(i)).is_some();
    ensure!(a.len() == 3, "usage: plot-hemisphere-maps IN_DIR OUT_DIR [--range-db LO HI] [--sector-focus]");
    std::fs::create_dir_all(&a[2])?;
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("look-") && n.ends_with(".h5"))).collect();
    files.sort();
    files.retain(|p| !p.to_string_lossy().ends_with("-sectors.h5"));
    ensure!(!files.is_empty(), "no look-NNN.h5 in {}", a[1]);
    let names = if sector { ["map_north_db", "map_south_db"] } else { ["map_north_excess_db", "map_south_excess_db"] };
    let (lo, hi) = match range {
        Some(r) => r,
        None if sector => {
            let mut all: Vec<f32> = Vec::new();
            for p in &files {
                let h = hdf5::File::open(p)?;
                for n in names {
                    all.extend(h.dataset(n)?.read_raw::<f32>()?.into_iter().filter(|v| v.is_finite() && *v > -100.));
                }
            }
            ensure!(!all.is_empty(), "no finite map values");
            all.sort_by(f32::total_cmp);
            let q = |f: f64| all[((all.len() - 1) as f64 * f) as usize] as f64;
            ((q(0.01)).floor(), (q(0.998)).ceil())
        }
        None => (-2., 31.),
    };
    eprintln!("display range {lo} to {hi} dB");
    // Graticule polylines every 30 degrees, clipped to |angle from centre| < 100 degrees.
    let mut grat: Vec<Vec<[f64; 2]>> = Vec::new();
    for lat in [-60., -30., 0., 30., 60.] {
        grat.push((-100..=100).filter_map(|lo| laea(lo as f64, lat)).collect());
    }
    for lon in [-90., -60., -30., 0., 30., 60., 90.] {
        grat.push((-90..=90).filter_map(|la| laea(lon, la as f64)).collect());
    }
    for path in files {
        let h = hdf5::File::open(&path)?;
        let ax_km = read_vec(&h, "map_axis_km")?;
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let step = ax_km[1] - ax_km[0];
        let edges: Vec<f64> = (0..=ax_km.len()).map(|i| ax_km[0] + (i as f64 - 0.5) * step).collect();
        let lim = ax_km[ax_km.len() - 1];
        let mut fig = Figure::new(IntendedUse::ArticleWide);
        fig.width_mm = 250.;
        fig.height_mm = 146.;
        fig.raster_dpi = 150.;
        let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
        for (i, (name, title)) in [(names[0], if sector { "North focus" } else { "North of the Doppler equator" }), (names[1], if sector { "South focus" } else { "South of the Doppler equator" })].iter().enumerate() {
            let v: Vec<f64> = h.dataset(name)?.read_raw::<f32>()?.into_iter().map(|x| if x.is_finite() { (x as f64).clamp(lo, hi) } else { f64::NAN }).collect();
            let mut ax = Axes::new([-lim, lim], [-lim, lim], "Equal-area east of 0\u{b0} E (km)", if i == 0 { "Equal-area north of 0\u{b0} N (km)" } else { "" });
            ax.xticks = vec![-2000., -1000., 0., 1000., 2000.];
            ax.yticks = if i == 0 { ax.xticks.clone() } else { Vec::new() };
            let mut panel = Panel::new(Rect::new(20. + i as f64 * 113., 10., 106., 106.), ax);
            panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges.clone(), v, sc)?));
            for g in &grat {
                let mut l = Line::new(g.clone(), "#7f7f7f");
                l.width_pt = 0.3;
                panel.push(Layer::Line(l));
            }
            fig.panels.push(panel);
            fig.labels.push(Label::new(title.to_string(), 20. + i as f64 * 113. + 53., 7.));
        }
        let ticks: Vec<f64> = ((lo / 5.).ceil() as i32..=(hi / 5.).floor() as i32).map(|v| 5. * v as f64).collect();
        let minutes = ((utc[1] - utc[0]) / 60.).round();
        let mut bar = Colorbar::new(Rect::new(20., 128., 219., 2.), sc, if sector { format!("Excess power over the reference noise per km\u{b2} (dB), sector-focused {minutes:.0}-minute look \u{b7} {} to {} UTC", stamp(utc[0]), &stamp(utc[1])[11..]) } else { format!("Echo power over the noise (dB), unfocused {minutes:.0}-minute look \u{b7} {} to {} UTC", stamp(utc[0]), &stamp(utc[1])[11..]) }, ticks);
        bar.horizontal = true;
        fig.colorbars.push(bar);
        let k = path.file_stem().unwrap().to_string_lossy().trim_start_matches("look-").to_string();
        fig.save(format!("{}/hemi-{k}.png", a[2]))?;
    }
    Ok(())
}
