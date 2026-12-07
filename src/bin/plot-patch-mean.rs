//! Render the all-look mean power of focused patches, one PNG per patch.
//!
//! plot-patch-mean OUTPUT_DIR PATCH_H5... [--median]
//! Each image shows the mean linear power over all looks on the patch's native focusing cells,
//! in dB relative to its median, on a grayscale stretched over the 1st..99th percentile (black
//! low, white high). Cells without support in every look are black. Existing PNGs newer than
//! their product are skipped. --median shows the per-cell median of the looks instead of the
//! mean, which rejects features present in only a few looks (Doppler streaks, mirror leakage).
//! --window E0 E1 N0 N1 (km) renders only that part of the patch, cell for cell, as NAME-window.png;
//! the grey scale is then stretched over the window's own percentiles.
//! --title NAME sets the place name in the heading (default: the file name).
//! --psf PSF_H5 (an fft-patch-looks --simulate product with the same look length and geometry)
//! adds the resolution to the subtitle: the mean over looks of the simulated point target's -3 dB
//! widths along the range direction and across it (Doppler), not the cell size.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;

/// Mean -3 dB widths (km) of the simulated point target along range and Doppler.
fn psf_widths(path: &str) -> Result<(f64, f64)> {
    let h = hdf5::File::open(path)?;
    let ds = h.dataset("simulated_fine_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let d = read_vec(&h, "simulated_fine_spacing_km")?[0];
    let ax = read_vec(&h, "range_axis_east_north")?;
    let (mut wr, mut wd) = (0., 0.);
    for l in 0..looks {
        let img = &p[l * n * n..(l + 1) * n * n];
        let k = (0..n * n).max_by(|&a, &b| img[a].total_cmp(&img[b])).unwrap();
        let (cy, cx, peak) = ((k / n) as f64, (k % n) as f64, img[k]);
        let at = |y: f64, x: f64| -> f64 {
            if y < 0. || x < 0. || y >= (n - 1) as f64 || x >= (n - 1) as f64 {
                return 0.;
            }
            let (y0, x0) = (y as usize, x as usize);
            let (fy, fx) = (y - y0 as f64, x - x0 as f64);
            (1. - fy) * ((1. - fx) * img[y0 * n + x0] + fx * img[y0 * n + x0 + 1]) + fy * ((1. - fx) * img[(y0 + 1) * n + x0] + fx * img[(y0 + 1) * n + x0 + 1])
        };
        let norm = (ax[2 * l] * ax[2 * l] + ax[2 * l + 1] * ax[2 * l + 1]).sqrt();
        let u = [ax[2 * l] / norm, ax[2 * l + 1] / norm];
        let half = |e: [f64; 2]| -> f64 {
            let mut t = 0.;
            while at(cy + t * e[1], cx + t * e[0]) > 0.5 * peak && t < n as f64 {
                t += 0.01;
            }
            t
        };
        wr += d * (half(u) + half([-u[0], -u[1]]));
        wd += d * (half([-u[1], u[0]]) + half([u[1], -u[0]]));
    }
    Ok((wr / looks as f64, wd / looks as f64))
}

fn render(path: &Path, out: &Path, median: bool, win: Option<&[f64]>, title: Option<&str>, res: Option<(f64, f64)>) -> Result<()> {
    let h = hdf5::File::open(path)?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let north = read_vec(&h, "north_km").unwrap_or_else(|_| east.clone());
    let c = read_vec(&h, "centre_lon_lat_deg")?;
    // A mean-only product holds one plane; report the looks that went into it.
    let shown_looks = read_vec(&h, "looks_averaged").ok().and_then(|v| v.first().map(|x| *x as usize)).unwrap_or(looks);
    let mean: Vec<f64> = (0..n * n)
        .map(|k| {
            let v: Vec<f64> = (0..looks).map(|l| p[l * n * n + k]).filter(|x| x.is_finite() && *x > 0.).collect();
            if v.len() < looks {
                f64::NAN
            } else if median {
                let mut v = v;
                v.sort_by(f64::total_cmp);
                let m = if looks % 2 == 1 { v[looks / 2] } else { 0.5 * (v[looks / 2 - 1] + v[looks / 2]) };
                10. * m.log10()
            } else {
                10. * (v.iter().sum::<f64>() / looks as f64).log10()
            }
        })
        .collect();
    // Optional window: keep cells whose centres fall inside it.
    let (xi, yi): (Vec<usize>, Vec<usize>) = match win {
        Some(w) => ((0..n).filter(|&i| east[i] >= w[0] && east[i] <= w[1]).collect(), (0..n).filter(|&j| north[j] >= w[2] && north[j] <= w[3]).collect()),
        None => ((0..n).collect(), (0..n).collect()),
    };
    ensure!(xi.len() > 1 && yi.len() > 1, "{}: window outside the patch", path.display());
    let mean: Vec<f64> = yi.iter().flat_map(|&j| xi.iter().map(move |&i| (j, i))).map(|(j, i)| mean[j * n + i]).collect();
    let (nx, ny) = (xi.len(), yi.len());
    let mut fin: Vec<f64> = mean.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "{}: too few supported cells", path.display());
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = mean.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let d = east[1] - east[0];
    let xe: Vec<f64> = (0..=nx).map(|i| east[xi[0]] - 0.5 * d + i as f64 * d).collect();
    let ye: Vec<f64> = (0..=ny).map(|j| north[yi[0]] - 0.5 * d + j as f64 * d).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 144.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([xe[0], xe[nx]], [ye[0], ye[ny]], "East (km)", "North (km)");
    let span = (xe[nx] - xe[0]).max(ye[ny] - ye[0]);
    let st = [1., 2., 5., 10., 20., 25., 50.].into_iter().find(|s| span / s <= 7.).unwrap_or(100.);
    let ticks = |a: f64, b: f64| ((a / st).ceil() as i32..=(b / st).floor() as i32).map(|i| i as f64 * st).collect::<Vec<f64>>();
    ax.xticks = ticks(xe[0], xe[nx]);
    ax.yticks = ticks(ye[0], ye[ny]);
    let mut panel = Panel::new(Rect::new(18., 22., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(xe, ye, shown, sc)?));
    fig.panels.push(panel);
    let ticks: Vec<f64> = {
        let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
        (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect()
    };
    let mut bar = Colorbar::new(Rect::new(18., 124., 94., 2.), sc, "Power relative to median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let (lon, lat) = ((c[0] + 180.).rem_euclid(360.) - 180., c[1]);
    let place = format!(
        "{:.1}° {}, {:.1}° {}",
        lat.abs(),
        if lat < 0. { "S" } else { "N" },
        lon.abs(),
        if lon < 0. { "W" } else { "E" }
    );
    let stem = path.file_stem().unwrap().to_string_lossy().replace('-', " ");
    let name = title.map(str::to_string).unwrap_or_else(|| stem.replace("patch", "Patch"));
    let look_s = read_vec(&h, "look_seconds").ok().and_then(|v| v.first().copied());
    let look = match look_s {
        Some(s) if s >= 3600. && (s / 3600.).fract().abs() < 1e-9 => format!(" {:.0} h", s / 3600.),
        Some(s) => format!(" {:.0} min", s / 60.),
        None => String::new(),
    };
    let cell = format!("{:.1}", 1e3 * d).trim_end_matches(".0").to_string();
    let stat = if median { "Median" } else { "Mean" };
    let sub = match res {
        Some((r, dop)) => format!("{stat} of {shown_looks} ×{look} looks; resolution {:.0} m range × {:.0} m Doppler; {cell} m cells", 1e3 * r, 1e3 * dop),
        None => format!("{stat} of {shown_looks} ×{look} looks, {cell} m cells, {:.0} MHz", 1e-6 * read_vec(&h, "carrier_hz").ok().and_then(|v| v.first().copied()).unwrap_or(440e6)),
    };
    fig.heading(format!("{name} at {place}"), Some(&sub))?;
    fig.save(out)?;
    Ok(())
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let median = a.iter().any(|v| v == "--median");
    a.retain(|v| v != "--median");
    let win: Option<Vec<f64>> = a.iter().position(|v| v == "--window").map(|i| a.drain(i..i + 5).skip(1).map(|s| s.parse().unwrap()).collect());
    let title: Option<String> = a.iter().position(|v| v == "--title").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let res = match a.iter().position(|v| v == "--psf").map(|i| a.drain(i..i + 2).nth(1).unwrap()) {
        Some(p) => Some(psf_widths(&p)?),
        None => None,
    };
    ensure!(a.len() >= 3, "usage: plot-patch-mean OUTPUT_DIR PATCH_H5... [--median] [--window E0 E1 N0 N1] [--title NAME] [--psf PSF_H5]");
    std::fs::create_dir_all(&a[1])?;
    for f in &a[2..] {
        let p = Path::new(f);
        let tag = win.as_ref().map(|w| format!("-{}_{}_{}_{}", w[0], w[1], w[2], w[3])).unwrap_or_default();
        let out = Path::new(&a[1]).join(format!("{}{tag}.png", p.file_stem().unwrap().to_string_lossy()));
        let fresh = out.metadata().and_then(|m| m.modified()).ok().zip(p.metadata().and_then(|m| m.modified()).ok()).is_some_and(|(o, i)| o >= i);
        if fresh {
            continue;
        }
        if let Err(e) = render(p, &out, median, win.as_deref(), title.as_deref(), res) {
            eprintln!("{e:#}");
        }
    }
    Ok(())
}
