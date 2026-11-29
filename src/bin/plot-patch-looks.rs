//! Render every retained 30-minute look of one focus-patch-looks product with one shared
//! grayscale scale: per-look frames (for an MP4) and a contact sheet of all looks.
//!
//! plot-patch-looks PATCH_H5 OUTPUT_DIR [TITLE] [--raw] [--average N]
//! The scale is the 1st..99th percentile of supported pixels pooled over all looks, in dB
//! relative to the pooled median; unsupported pixels are black. No temporal averaging.
//! --average N averages power over non-overlapping N x N blocks of the focusing grid (a
//! spatial display multilook that reduces speckle); the cell size grows by N and trailing
//! rows/columns that do not fill a block are dropped. Complex samples are not combined.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;

fn edges(c: &[f64]) -> Vec<f64> {
    let step = c[1] - c[0];
    (0..=c.len()).map(|i| c[0] + (i as f64 - 0.5) * step).collect()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let usage = "usage: plot-patch-looks PATCH_H5 OUTPUT_DIR [TITLE] [--raw] [--average N]";
    let mut raw = false;
    let mut block = 1usize;
    let mut positional: Vec<&String> = Vec::new();
    let mut it = a.iter().skip(1);
    while let Some(v) = it.next() {
        match v.as_str() {
            "--raw" => raw = true,
            "--average" => {
                block = it.next().ok_or_else(|| anyhow::anyhow!("{usage}"))?.parse()?;
                ensure!(block >= 1, "--average must be at least 1");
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
        let step = 30.;
        let e = edges(&east);
        ((e[0] / step).ceil() as i32..=(e[e.len() - 1] / step).floor() as i32)
            .map(|i| i as f64 * step)
            .collect::<Vec<_>>()
    };
    let bar_ticks: Vec<f64> = {
        let step = if hi - lo > 12. { 4. } else { 2. };
        ((lo / step).ceil() as i32..=(hi / step).floor() as i32).map(|x| step * x as f64).collect()
    };
    let (xe, ye) = (edges(&east), edges(&north));
    let unit = if raw { "uncorrected" } else { "scattering-normalized" };
    let cell = (east[1] - east[0]).abs();
    // Products pooled from a finer focusing grid say so; plain patches are point samples.
    let pooled = h.attr("power_pooling").is_ok();
    let display = if block > 1 {
        format!("; {block}$\\times${block} power average, {cell:.1} km cells")
    } else if pooled {
        format!("; power pooled into {cell:.1} km cells")
    } else {
        String::new()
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

    let cols = 5;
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
        Some(&format!("{looks} half-overlapping 30-minute looks, start times UTC; {terrain}{display}")),
    )?;
    fig.save(out.join("looks.png"))?;
    println!("{looks} looks; scale {lo:.1}..{hi:.1} dB re median");
    Ok(())
}
