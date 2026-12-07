//! Render every retained look of one focus-patch-looks product with one shared
//! grayscale scale: per-look frames (for an MP4) and a contact sheet of all looks.
//!
//! plot-patch-looks PATCH_H5 OUTPUT_DIR [TITLE] [--raw] [--average N] [--geometry SECTOR_STATES_H5]
//! The scale is the 1st..99th percentile of supported pixels pooled over all looks, in dB
//! relative to the pooled median; unsupported pixels are black. No temporal averaging.
//! --average N averages power over non-overlapping N x N blocks of the focusing grid (a
//! spatial display multilook that reduces speckle); the cell size grows by N and trailing
//! rows/columns that do not fill a block are dropped. Complex samples are not combined.
//! --geometry adds small arrows for the local directions of increasing two-way delay (range)
//! and increasing Doppler frequency at the patch centre, evaluated at each look's mid-time.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    *,
};
use rustplotlib::*;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

/// Unit east/north directions of increasing delay and increasing Doppler frequency at the
/// patch centre for each look, from the cached 10-minute Chebyshev frame blocks.
fn directions(path: &Path, centre: &[f64], utc: &[f64]) -> Result<Vec<([f64; 2], [f64; 2])>> {
    let g = hdf5::File::open(path)?;
    let raw = read_vec(&g, "frames")?;
    let exp = Experiment::open(path.parent().unwrap_or(Path::new(".")))?;
    frame::set_ipp(exp.ipp_s);
    let nb = exp.blocks();
    ensure!(raw.len() == nb * 13 * 36, "unexpected frame cache shape");
    let epoch = exp.epoch;
    let (lon, lat) = (centre[0].to_radians(), centre[1].to_radians());
    let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
    let east = [-lon.sin(), lon.cos(), 0.];
    let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
    let step = 1.0; // km
    let at = |b: [f64; 3]| -> [f64; 3] { [0, 1, 2].map(|k| R * up[k] + step * b[k]) };
    let points = [up.map(|u| R * u), at(east), at(north)];
    let mut out = Vec::new();
    for w in utc.chunks_exact(2) {
        let t = 0.5 * (w[0] + w[1]) - epoch;
        let block = ((t / 600.) as usize).min(nb - 1);
        let x = ((t - 600. * block as f64 - 300.) / 300.).clamp(-1., 1.);
        let frames: Vec<_> = raw[block * 13 * 36..(block + 1) * 13 * 36]
            .chunks_exact(36)
            .map(|v| Frame { data: v.try_into().unwrap() })
            .collect();
        let delays: Vec<[f64; 3]> = frames.iter().map(|f| points.map(|p| f.delay(p))).collect();
        // Differences against the centre keep full precision in the small spatial gradients.
        let gradient = |axis: usize| {
            let c = fit(&delays.iter().map(|d| d[axis] - d[0]).collect::<Vec<_>>());
            let h = 1e-3;
            (eval(&c, x), (eval(&c, x + h) - eval(&c, x - h)) / (2. * h))
        };
        let ((re, de), (rn, dn)) = (gradient(1), gradient(2));
        let unit = |v: [f64; 2]| {
            let n = v[0].hypot(v[1]);
            [v[0] / n, v[1] / n]
        };
        // Doppler frequency is proportional to minus the delay rate.
        out.push((unit([re, rn]), unit([-de, -dn])));
    }
    Ok(out)
}

/// Draw both arrows from a common origin set back from the corner they point toward, so the
/// arrows and their labels stay inside the panel.
fn arrow_pair(panel: &mut Panel, xe: &[f64], ye: &[f64], dirs: ([f64; 2], [f64; 2]), labels: [&str; 2], margin: f64) {
    let span = xe[xe.len() - 1] - xe[0];
    let length = 0.08 * span;
    let inset = 2.2 * length + margin;
    let mean = [dirs.0[0] + dirs.1[0], dirs.0[1] + dirs.1[1]];
    let x = if mean[0] < 0. { xe[0] + inset } else { xe[xe.len() - 1] - inset };
    let y = if mean[1] < 0. { ye[0] + inset } else { ye[ye.len() - 1] - inset };
    // Labels are pushed apart along the difference of the two directions, so near-parallel
    // arrows still get separate labels.
    let d = [dirs.0[0] - dirs.1[0], dirs.0[1] - dirs.1[1]];
    let n = d[0].hypot(d[1]);
    let away = if n > 0.2 { [d[0] / n, d[1] / n] } else { [-dirs.0[1], dirs.0[0]] };
    arrow(panel, [x, y], dirs.0, length, labels[0], away);
    arrow(panel, [x, y], dirs.1, length, labels[1], [-away[0], -away[1]]);
}

/// A thin arrow with a filled head, in data coordinates, plus its label.
fn arrow(panel: &mut Panel, origin: [f64; 2], dir: [f64; 2], length: f64, label: &str, away: [f64; 2]) {
    let tip = [origin[0] + length * dir[0], origin[1] + length * dir[1]];
    let mut shaft = Line::new(vec![origin, tip], "#ffffff");
    shaft.width_pt = 0.7;
    panel.push(Layer::Line(shaft));
    let (head, half) = (0.22 * length, 0.09 * length);
    let base = [tip[0] - head * dir[0], tip[1] - head * dir[1]];
    let side = [-dir[1] * half, dir[0] * half];
    let mut tri = Line::new(
        vec![tip, [base[0] + side[0], base[1] + side[1]], [base[0] - side[0], base[1] - side[1]], tip],
        "#ffffff",
    );
    tri.width_pt = 0.4;
    tri.fill = Some("#ffffff".into());
    panel.push(Layer::Line(tri));
    let at = [
        tip[0] + 0.5 * length * (dir[0] + away[0]),
        tip[1] + 0.5 * length * (dir[1] + away[1]),
    ];
    panel.label_at(label.to_string(), at).color = "#ffffff".into();
}

fn edges(c: &[f64]) -> Vec<f64> {
    let step = c[1] - c[0];
    (0..=c.len()).map(|i| c[0] + (i as f64 - 0.5) * step).collect()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let usage = "usage: plot-patch-looks PATCH_H5 OUTPUT_DIR [TITLE] [--raw] [--average N] [--geometry SECTOR_STATES_H5]";
    let mut raw = false;
    let mut block = 1usize;
    let mut geometry: Option<std::path::PathBuf> = None;
    let mut positional: Vec<&String> = Vec::new();
    let mut it = a.iter().skip(1);
    while let Some(v) = it.next() {
        match v.as_str() {
            "--raw" => raw = true,
            "--average" => {
                block = it.next().ok_or_else(|| anyhow::anyhow!("{usage}"))?.parse()?;
                ensure!(block >= 1, "--average must be at least 1");
            }
            "--geometry" => {
                geometry = Some(it.next().ok_or_else(|| anyhow::anyhow!("{usage}"))?.into());
            }
            f if f.starts_with("--") => anyhow::bail!("unknown option {f}; {usage}"),
            _ => positional.push(v),
        }
    }
    ensure!(positional.len() >= 2, "{usage}");
    let h = hdf5::File::open(Path::new(positional[0]))?;
    let out = Path::new(positional[1]);
    let title = positional.get(2).map(|s| s.as_str()).unwrap_or("Patch");
    std::fs::create_dir_all(out)?;
    let east0 = read_vec(&h, "east_km")?;
    let north0 = read_vec(&h, "north_km")?;
    let centre = read_vec(&h, "centre_lon_lat_deg")?;
    let utc = read_vec(&h, "utc_look_start_end_s")?;
    let arrows = geometry.as_deref().map(|g| directions(g, &centre, &utc)).transpose()?;
    if let Some(dirs) = &arrows {
        // Unit east/north directions of increasing delay and Doppler, per look, for analysis.
        for (k, (r, d)) in dirs.iter().enumerate() {
            println!("look {:2}: range ({:+.3}, {:+.3}) doppler ({:+.3}, {:+.3})", k + 1, r[0], r[1], d[0], d[1]);
        }
    }
    let key = if raw { "look_power" } else { "normalized_look_power" };
    let shape = h.dataset(key)?.shape();
    let (looks, ny0, nx0) = (shape[0], shape[1], shape[2]);
    ensure!(ny0 == north0.len() && nx0 == east0.len());
    let power0 = read_vec(&h, key)?;
    // Block power average: a block is supported only if all of its pixels are supported.
    let (ny, nx) = (ny0 / block, nx0 / block);
    ensure!(ny >= 2 && nx >= 2, "--average {block} leaves fewer than 2x2 cells");
    let centres = |c: &[f64], n: usize| -> Vec<f64> {
        (0..n).map(|i| c[i * block..(i + 1) * block].iter().sum::<f64>() / block as f64).collect()
    };
    let (east, north) = (centres(&east0, nx), centres(&north0, ny));
    let mut power = vec![f64::NAN; looks * ny * nx];
    for k in 0..looks {
        for j in 0..ny {
            for i in 0..nx {
                let mut sum = 0.;
                let mut ok = true;
                for dj in 0..block {
                    for di in 0..block {
                        let p = power0[(k * ny0 + j * block + dj) * nx0 + i * block + di];
                        ok &= p.is_finite() && p > 0.;
                        sum += p;
                    }
                }
                if ok {
                    power[(k * ny + j) * nx + i] = sum / (block * block) as f64;
                }
            }
        }
    }
    // Text metadata is stored as root attributes; a missing model is an error, not a guess.
    let surface = h.attr("surface_model")?.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string();
    let terrain = if surface.contains("LOLA") {
        "LOLA LDEM\\_64 surface"
    } else if surface.contains("sphere") {
        "spherical surface"
    } else {
        anyhow::bail!("unrecognised surface model: {surface}")
    };

    let mut pooled: Vec<f64> = power.iter().copied().filter(|v| v.is_finite() && *v > 0.).collect();
    ensure!(!pooled.is_empty(), "no supported pixels");
    pooled.sort_unstable_by(f64::total_cmp);
    let median = pooled[pooled.len() / 2];
    let db = |p: f64| 10. * (p / median).log10();
    let lo = db(pooled[pooled.len() / 100]);
    let hi = db(pooled[pooled.len() * 99 / 100]);
    ensure!(lo < hi);
    // Unsupported pixels take the low end of the fixed scale, which renders black.
    let frame = |k: usize| -> Vec<f64> {
        power[k * nx * ny..(k + 1) * nx * ny]
            .iter()
            .map(|&p| if p.is_finite() && p > 0. { db(p).clamp(lo, hi) } else { lo })
            .collect()
    };
    let ticks = {
        // Up to about five ticks across the patch.
        let e = edges(&east);
        let width = e[e.len() - 1] - e[0];
        let step = [10., 20., 30., 50., 100., 200., 250., 500.]
            .into_iter()
            .find(|s| width / s <= 5.)
            .unwrap_or(1000.);
        ((e[0] / step).ceil() as i32..=(e[e.len() - 1] / step).floor() as i32)
            .map(|i| i as f64 * step)
            .collect::<Vec<_>>()
    };
    let bar_ticks: Vec<f64> = {
        let step = [1., 2., 4., 5., 10., 20., 50.].into_iter().find(|s| (hi - lo) / s <= 7.).unwrap_or(100.);
        ((lo / step).ceil() as i32..=(hi / step).floor() as i32).map(|x| step * x as f64).collect()
    };
    let (xe, ye) = (edges(&east), edges(&north));
    let unit = if raw { "uncorrected" } else { "scattering-normalized" };
    let cell = (east[1] - east[0]).abs();
    // Products pooled from a finer focusing grid say so; plain patches are point samples.
    let pooled = h.attr("power_pooling").is_ok();
    let size = if cell < 0.995 { format!("{:.0} m", 1e3 * cell) } else { format!("{cell:.1} km") };
    let display = if block > 1 {
        format!("; {block}$\\times${block} power average, {size} cells")
    } else if pooled {
        format!("; power pooled into {size} cells")
    } else {
        format!("; point samples every {cell:.2} km")
    };
    let place = format!(
        "{title}: {:.2}° {}, {:.2}° {}",
        centre[1].abs(),
        if centre[1] < 0. { "S" } else { "N" },
        centre[0].rem_euclid(360.),
        "E"
    );

    for k in 0..looks {
        let mut fig = Figure::new(IntendedUse::ArticleWide);
        fig.width_mm = 150.;
        fig.height_mm = 165.;
        fig.raster_dpi = 200.;
        let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
        let mut ax = Axes::new(
            [xe[0], xe[xe.len() - 1]],
            [ye[0], ye[ye.len() - 1]],
            "East of patch centre (km)",
            "North of patch centre (km)",
        );
        ax.xticks = ticks.clone();
        ax.yticks = ticks.clone();
        let mut panel = Panel::new(Rect::new(22., 22., 114., 114.), ax);
        panel.push(Layer::Pcolormesh(Field::new(xe.clone(), ye.clone(), frame(k), sc)?));
        if let Some(a) = &arrows {
            arrow_pair(&mut panel, &xe, &ye, a[k], ["range", "Doppler"], 0.07 * (xe[xe.len() - 1] - xe[0]));
        }
        fig.panels.push(panel);
        let mut bar = Colorbar::new(
            Rect::new(22., 150., 114., 2.),
            sc,
            format!("Look power, {unit}, relative to all-look median (dB)"),
            bar_ticks.clone(),
        );
        bar.horizontal = true;
        fig.colorbars.push(bar);
        fig.heading(
            place.clone(),
            Some(&format!(
                "Look {} of {looks}: {} to {}; {terrain}{display}",
                k + 1,
                stamp(utc[2 * k]),
                stamp(utc[2 * k + 1])
            )),
        )?;
        fig.save(out.join(format!("look-{:02}.png", k + 1)))?;
    }

    let cols = if looks > 15 { 8 } else { 5 };
    let rows = looks.div_ceil(cols);
    let size = 52.;
    let gap = 16.;
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 30. + cols as f64 * (size + gap);
    fig.height_mm = 34. + rows as f64 * (size + 16.) + 14.;
    fig.raster_dpi = 200.;
    let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, power_colormap())?);
    for k in 0..looks {
        let (r, c) = (k / cols, k % cols);
        let mut ax = Axes::new(
            [xe[0], xe[xe.len() - 1]],
            [ye[0], ye[ye.len() - 1]],
            if r + 1 == rows { "East (km)" } else { "" },
            if c == 0 { "North (km)" } else { "" },
        );
        ax.xticks = ticks.clone();
        ax.yticks = ticks.clone();
        let mut panel = Panel::new(
            Rect::new(24. + c as f64 * (size + gap), 26. + r as f64 * (size + 16.), size, size),
            ax,
        );
        panel.push(Layer::Pcolormesh(Field::new(xe.clone(), ye.clone(), frame(k), sc)?));
        if let Some(a) = &arrows {
            arrow_pair(&mut panel, &xe, &ye, a[k], ["r", "D"], 0.06 * (xe[xe.len() - 1] - xe[0]));
        }
        fig.panels.push(panel);
        fig.labels.push(Label::new(
            format!("{}", &stamp(utc[2 * k])[11..16]),
            24. + c as f64 * (size + gap) + size / 2.,
            24.5 + r as f64 * (size + 16.),
        ));
    }
    let mut bar = Colorbar::new(
        Rect::new(24., fig.height_mm - 16., cols as f64 * (size + gap) - gap, 2.),
        sc,
        format!("Look power, {unit}, relative to all-look median (dB)"),
        bar_ticks,
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.heading(
        place,
        Some(&format!("{looks} half-overlapping {:.0}-minute looks, start times UTC; {terrain}{display}", (utc[1] - utc[0]) / 60.)),
    )?;
    fig.save(out.join("looks.png"))?;
    println!("{looks} looks; scale {lo:.1}..{hi:.1} dB re median");
    Ok(())
}
