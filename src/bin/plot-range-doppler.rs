//! Render the unmapped delay-Doppler images of disc-looks products as animation frames.
//!
//! plot-range-doppler IN_DIR OUT_DIR [--range-db LO HI]
//!
//! Each look-NNN.h5 becomes OUT_DIR/rd-NNN.png: echo power over the noise of its delay bin, minus
//! one (dB, grayscale, black low), against Doppler relative to the Moon centre and slant range
//! beyond the predicted leading edge (c/2 times the two-way delay from the centre, plus the
//! 1737.4 km sphere radius). The power is first integrated incoherently over blocks of delay bins
//! and Doppler cells about one rendered pixel in size, trading resolution for dynamic range.
//! Without --range-db the display runs from three standard deviations of the integrated noise to
//! the 99.8th percentile of the first look's echo region, and is then kept for every frame.
use anyhow::{ensure, Result};
use lunar_sar::{power_colormap, read_vec};
use rustplotlib::*;

const R: f64 = 1737.4;
const C_KM: f64 = 299_792.458;
const DPI: f64 = 150.;
const PANEL_W_MM: f64 = 150.;
const PANEL_H_MM: f64 = 90.;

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
        let dop0 = read_vec(&h, "range_doppler_doppler_hz")?;
        let km0: Vec<f64> = read_vec(&h, "range_doppler_delay_from_centre_s")?.iter().map(|d| 0.5 * C_KM * d + R).collect();
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        // Incoherent integration down to the plot's pixel grid: average the power over blocks of
        // fr delay bins x fc Doppler cells so one block is about one rendered pixel.
        let (nb0, nd0) = (km0.len(), dop0.len());
        let fc = ((nd0 as f64 / (PANEL_W_MM * DPI / 25.4)).round() as usize).max(1);
        let fr = ((nb0 as f64 / (PANEL_H_MM * DPI / 25.4)).round() as usize).max(1);
        let (nb, nd) = (nb0 / fr, nd0 / fc);
        let avg = |x: &[f64], f: usize, n: usize| (0..n).map(|i| x[i * f..(i + 1) * f].iter().sum::<f64>() / f as f64).collect::<Vec<f64>>();
        let (km, dop) = (avg(&km0, fr, nb), avg(&dop0, fc, nd));
        let mut excess = vec![0f64; nb * nd];
        for b in 0..nb {
            for c in 0..nd {
                let mut acc = 0.;
                for i in b * fr..(b + 1) * fr {
                    for j in c * fc..(c + 1) * fc {
                        acc += snr[i * nd0 + j] as f64;
                    }
                }
                excess[b * nd + c] = acc / (fr * fc) as f64 - 1.;
            }
        }
        let db: Vec<f64> = excess.iter().map(|&v| 10. * v.max(1e-6).log10()).collect();
        let (lo, hi) = *scale.get_or_insert_with(|| {
            // Floor: three standard deviations of the integrated noise (Doppler |f| >= 6.5 Hz, outside
            // the disc); top: 99.8th percentile inside the echo region.
            let (mut nz, mut v) = (Vec::new(), Vec::new());
            for (b, &r) in km.iter().enumerate() {
                for (c, &f) in dop.iter().enumerate() {
                    let e = excess[b * nd + c];
                    if f.abs() >= 6.5 {
                        nz.push(e);
                    } else if r > 20. && r < R && f.abs() < 5. {
                        v.push(db[b * nd + c]);
                    }
                }
            }
            let m = nz.iter().sum::<f64>() / nz.len() as f64;
            let sd = (nz.iter().map(|e| (e - m) * (e - m)).sum::<f64>() / nz.len() as f64).sqrt();
            v.sort_by(f64::total_cmp);
            ((10. * (3. * sd).log10()).floor(), v[((v.len() - 1) as f64 * 0.998) as usize].ceil())
        });
        eprintln!("{}: {fr} x {fc} cells per pixel ({:.1} km x {:.0} mHz), display {lo} to {hi} dB", path.display(), km[1] - km[0], 1e3 * (dop[1] - dop[0]));
        let mut fig = Figure::new(IntendedUse::ArticleWide);
        fig.width_mm = 180.;
        fig.height_mm = 125.;
        fig.raster_dpi = DPI;
        let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
        let mut ax = Axes::new([-8., 8.], [km[0], km[km.len() - 1]], "Doppler relative to the Moon centre (Hz)", "Slant range beyond predicted leading edge (km)");
        ax.xticks = vec![-8., -4., 0., 4., 8.];
        ax.yticks = vec![0., 500., 1000., 1500.];
        let mut panel = Panel::new(Rect::new(22., 14., PANEL_W_MM, PANEL_H_MM), ax);
        let vals: Vec<f64> = db.iter().map(|v| v.clamp(lo, hi)).collect();
        panel.push(Layer::Pcolormesh(Field::new(edges(&dop), edges(&km), vals, sc)?));
        fig.panels.push(panel);
        let ticks: Vec<f64> = ((lo / 5.).ceil() as i32..=(hi / 5.).floor() as i32).map(|v| 5. * v as f64).collect();
        let mut bar = Colorbar::new(Rect::new(22., 116., PANEL_W_MM, 2.), sc, "Echo power over the noise (dB)".to_string(), ticks);
        bar.horizontal = true;
        fig.colorbars.push(bar);
        let minutes = ((utc[1] - utc[0]) / 60.).round();
        // Products from other instruments may describe their own processing in a subtitle attribute.
        let sub = h.attr("subtitle").ok().and_then(|a| a.read_scalar::<hdf5::types::VarLenUnicode>().ok()).map(|v| v.to_string()).unwrap_or_else(|| {
            format!("Unfocused {minutes:.0}-minute lunar range-Doppler map, incoherently integrated to the plot grid; Moon-centre motion removed; {}", iono_note(&h))
        });
        fig.heading(format!("{} to {} UTC", stamp(utc[0]), &stamp(utc[1])[11..]), Some(&sub))?;
        let k = path.file_stem().unwrap().to_string_lossy().trim_start_matches("look-").to_string();
        fig.save(format!("{}/rd-{k}.png", a[2]))?;
    }
    Ok(())
}
