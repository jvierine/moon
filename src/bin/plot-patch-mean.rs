//! Render the all-look mean power of focused patches, one PNG per patch.
//!
//! plot-patch-mean OUTPUT_DIR PATCH_H5... [--median]
//! Each image shows the mean linear power over all looks on the patch's native focusing cells,
//! in dB relative to its median, on a grayscale stretched over the 1st..99th percentile (black
//! low, white high). Cells without support in every look are black. Existing PNGs newer than
//! their product are skipped. --median shows the per-cell median of the looks instead of the
//! mean, which rejects features present in only a few looks (Doppler streaks, mirror leakage).
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;

fn render(path: &Path, out: &Path, median: bool) -> Result<()> {
    let h = hdf5::File::open(path)?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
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
    let mut fin: Vec<f64> = mean.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "{}: too few supported cells", path.display());
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = mean.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let d = east[1] - east[0];
    let edges: Vec<f64> = (0..=n).map(|i| east[0] - 0.5 * d + i as f64 * d).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 144.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", "North (km)");
    let span = edges[n] - edges[0];
    let st = [10., 20., 25., 50.].into_iter().find(|s| span / s <= 7.).unwrap_or(100.);
    ax.xticks = ((edges[0] / st).ceil() as i32..=(edges[n] / st).floor() as i32).map(|i| i as f64 * st).collect();
    ax.yticks = ax.xticks.clone();
    let mut panel = Panel::new(Rect::new(18., 22., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, shown, sc)?));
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
    fig.heading(format!("{} at {place}", stem.replace("patch", "Patch")), Some(&format!("{} of {looks} looks, {:.0} m cells, 440 MHz", if median { "Median" } else { "Mean" }, 1e3 * d).replace(&format!("of {looks} looks"), &format!("of {shown_looks} looks"))))?;
    fig.save(out)?;
    Ok(())
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let median = a.iter().any(|v| v == "--median");
    a.retain(|v| v != "--median");
    ensure!(a.len() >= 3, "usage: plot-patch-mean OUTPUT_DIR PATCH_H5... [--median]");
    std::fs::create_dir_all(&a[1])?;
    for f in &a[2..] {
        let p = Path::new(f);
        let out = Path::new(&a[1]).join(format!("{}.png", p.file_stem().unwrap().to_string_lossy()));
        let fresh = out.metadata().and_then(|m| m.modified()).ok().zip(p.metadata().and_then(|m| m.modified()).ok()).is_some_and(|(o, i)| o >= i);
        if fresh {
            continue;
        }
        if let Err(e) = render(p, &out, median) {
            eprintln!("{e:#}");
        }
    }
    Ok(())
}
