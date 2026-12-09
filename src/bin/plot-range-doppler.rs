//! Render the unmapped delay-Doppler images of disc-looks products as animation frames.
//!
//! plot-range-doppler IN_DIR OUT_DIR [--range-db LO HI]
//!
//! Each look-NNN.h5 becomes OUT_DIR/rd-NNN.png: power over the noise of its delay bin (dB,
//! grayscale, black low) against Doppler relative to the Moon centre and slant range beyond the
//! predicted leading edge (c/2 times the two-way delay from the centre, plus the 1737.4 km
//! sphere radius). Without --range-db the display range is the 1st to 99.7th percentile of the
//! first look inside the echo region, and the same range is used for every frame.
use anyhow::{ensure, Result};
use lunar_sar::{power_colormap, read_vec};
use rustplotlib::*;

const R: f64 = 1737.4;
const C_KM: f64 = 299_792.458;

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

fn edges(x: &[f64]) -> Vec<f64> {
    let step = x[1] - x[0];
    (0..=x.len()).map(|i| x[0] + (i as f64 - 0.5) * step).collect()
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let range = a.iter().position(|v| v == "--range-db").map(|i| {
        let v: Vec<f64> = a.drain(i..i + 3).skip(1).map(|s| s.parse().unwrap()).collect();
        (v[0], v[1])
    });
    ensure!(a.len() == 3, "usage: plot-range-doppler IN_DIR OUT_DIR [--range-db LO HI]");
    std::fs::create_dir_all(&a[2])?;
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("look-") && n.ends_with(".h5"))).collect();
    files.sort();
    ensure!(!files.is_empty(), "no look-NNN.h5 in {}", a[1]);
    let mut scale: Option<(f64, f64)> = range;
    for path in files {
        let h = hdf5::File::open(&path)?;
        let snr: Vec<f32> = h.dataset("range_doppler_snr")?.read_raw::<f32>()?;
        let dop = read_vec(&h, "range_doppler_doppler_hz")?;
        let km: Vec<f64> = read_vec(&h, "range_doppler_delay_from_centre_s")?.iter().map(|d| 0.5 * C_KM * d + R).collect();
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let db: Vec<f64> = snr.iter().map(|&v| 10. * (v as f64).max(1e-3).log10()).collect();
        let (lo, hi) = *scale.get_or_insert_with(|| {
            // Percentiles inside the echo region (beyond the leading edge, |f| < 6 Hz).
            let mut v: Vec<f64> = Vec::new();
            for (b, &r) in km.iter().enumerate() {
                for (c, &f) in dop.iter().enumerate() {
                    if r > 20. && r < R && f.abs() < 6. {
                        v.push(db[b * dop.len() + c]);
                    }
                }
            }
            v.sort_by(f64::total_cmp);
            let q = |p: f64| v[((v.len() - 1) as f64 * p) as usize];
            (q(0.01).floor(), q(0.997).ceil())
        });
        let mut fig = Figure::new(IntendedUse::ArticleWide);
        fig.width_mm = 180.;
        fig.height_mm = 125.;
        fig.raster_dpi = 150.;
        let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
        let mut ax = Axes::new([-8., 8.], [km[0], km[km.len() - 1]], "Doppler relative to the Moon centre (Hz)", "Slant range beyond predicted leading edge (km)");
        ax.xticks = vec![-8., -4., 0., 4., 8.];
        ax.yticks = vec![0., 500., 1000., 1500.];
        let mut panel = Panel::new(Rect::new(22., 14., 150., 90.), ax);
        let vals: Vec<f64> = db.iter().map(|v| v.clamp(lo, hi)).collect();
        panel.push(Layer::Pcolormesh(Field::new(edges(&dop), edges(&km), vals, sc)?));
        fig.panels.push(panel);
        let ticks: Vec<f64> = ((lo / 5.).ceil() as i32..=(hi / 5.).floor() as i32).map(|v| 5. * v as f64).collect();
        let mut bar = Colorbar::new(Rect::new(22., 116., 150., 2.), sc, "Power over the noise of the same delay (dB)".to_string(), ticks);
        bar.horizontal = true;
        fig.colorbars.push(bar);
        let minutes = ((utc[1] - utc[0]) / 60.).round();
        fig.heading(format!("{} to {} UTC", stamp(utc[0]), &stamp(utc[1])[11..]), Some(&format!("Unfocused {minutes:.0}-minute lunar range-Doppler map; Moon-centre motion removed; {}", iono_note(&h))))?;
        let k = path.file_stem().unwrap().to_string_lossy().trim_start_matches("look-").to_string();
        fig.save(format!("{}/rd-{k}.png", a[2]))?;
    }
    Ok(())
}
