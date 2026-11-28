use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn median(mut x: Vec<f64>) -> f64 {
    x.retain(|v| v.is_finite());
    x.sort_by(f64::total_cmp);
    if x.is_empty() {
        f64::NAN
    } else {
        x[x.len() / 2]
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    #[cfg(feature = "mpi")]
    if a.get(2).map(String::as_str) == Some("--mpi-animation") {
        use mpi::traits::*;
        let universe = mpi::initialize().expect("initialize MPI renderer");
        let world = universe.world();
        for i in (world.rank() as usize..24).step_by(world.size() as usize) {
            let result = range_doppler_file(
                p,
                &p.join(format!("animation/map-{i:03}.h5")),
                &p.join(format!("animation/frame-{i:03}.png")),
            );
            if let Err(e) = result {
                eprintln!("frame {i}: {e:#}");
                world.abort(1)
            }
        }
        world.barrier();
        return Ok(());
    }
    if a.get(2).map(String::as_str) == Some("--rd-only") {
        return range_doppler(p);
    }
    if a.get(2).map(String::as_str) == Some("--rd-map") {
        return range_doppler_file(p, Path::new(&a[3]), Path::new(&a[4]));
    }
    geometry(p)?;
    profiles(p)?;
    folded(p)?;
    range_doppler(p)?;
    Ok(())
}
fn geometry(p: &Path) -> Result<()> {
    let h = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let t = read_vec(&h, "utc_s")?;
    let day = (t[0] / 86400.).floor() * 86400.;
    let x: Vec<_> = t.iter().map(|v| (v - day) / 3600.).collect();
    let near = read_vec(&h, "near_delay_s")?;
    let limb = read_vec(&h, "limb_delay_s")?;
    let center = read_vec(&h, "center_delay_s")?;
    let ipp = read_vec(&h, "ipp_s")?;
    let gate = read_vec(&h, "gate_start_s")?;
    let end = read_vec(&h, "gate_end_s")?;
    let fd = read_vec(&h, "doppler_hz")?;
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 215.;
    f.raster_dpi = 160.;
    f.labels.push(Label::new(
        "Sanya lunar geometry: 27–28 November 2026 UTC",
        110.,
        6.,
    ));
    for k in 0..3 {
        let lim = match k {
            0 => [354., 360.2],
            1 => [0., 65.],
            _ => [-1200., 750.],
        };
        let yl = match k {
            0 => "One-way slant range (1000 km)",
            1 => "Two-way delay modulo IPP (ms)",
            _ => "Echo Doppler at 440 MHz (Hz)",
        };
        let mut ax = Axes::new(
            [x[0], *x.last().unwrap()],
            lim,
            if k == 2 { "UTC" } else { "" },
            yl,
        );
        ax.xticks = vec![17., 18., 19., 20., 21., 22., 23., 24.];
        ax.xticklabels = Some(
            [
                "17:00", "18:00", "19:00", "20:00", "21:00", "22:00", "23:00", "00:00",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        );
        let mut panel = Panel::new(Rect::new(28., 17. + k as f64 * 64., 181., 48.), ax);
        let mut line = |y: Vec<f64>, col: &str| {
            panel.push(Layer::Line(Line::new(
                x.iter().zip(y).map(|(a, b)| [*a, b]).collect(),
                col,
            )));
        };
        match k {
            0 => {
                line(
                    center.iter().map(|v| v * LIGHT / 2000.).collect(),
                    "#777777",
                );
                line(near.iter().map(|v| v * LIGHT / 2000.).collect(), "#166ca0");
                line(limb.iter().map(|v| v * LIGHT / 2000.).collect(), "#d77416");
            }
            1 => {
                line(gate.iter().map(|v| v * 1000.).collect(), "#bbbbbb");
                line(end.iter().map(|v| v * 1000.).collect(), "#bbbbbb");
                line(ipp.iter().map(|v| v * 1000.).collect(), "#333333");
                line(
                    (0..t.len()).map(|i| (near[i] % ipp[i]) * 1000.).collect(),
                    "#166ca0",
                );
                line(
                    (0..t.len())
                        .map(|i| (limb[i] - (near[i] / ipp[i]).floor() * ipp[i]) * 1000.)
                        .collect(),
                    "#d77416",
                );
            }
            _ => {
                line(fd.clone(), "#166ca0");
            }
        };
        f.panels.push(panel);
    }
    f.labels.push(Label::new(
        "Blue: leading edge; orange: limb; grey: centre / receive gate; black: IPP",
        115.,
        211.,
    ));
    f.save(p.join("geometry-rust.png"))?;
    Ok(())
}
fn profiles(p: &Path) -> Result<()> {
    let dir = p.join("profiles-rust");
    if !dir.exists() {
        return Ok(());
    }
    let mut rows = vec![];
    for ent in std::fs::read_dir(dir)? {
        let path = ent?.path();
        if path.extension().and_then(|v| v.to_str()) != Some("h5") {
            continue;
        }
        let h = hdf5::File::open(&path)?;
        let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
        let pp = read_vec(&h, "decoded_power")?;
        let tt = read_vec(&h, "utc_s")?;
        let t = tt.iter().sum::<f64>() / tt.len() as f64;
        let n = r.len();
        let mut db = vec![0.; n];
        {
            let s = if pp.len() == 2 * n { 1 } else { 0 };
            let noise = median(
                (0..n)
                    .filter(|i| r[*i] > 1850. && r[*i] < 2200.)
                    .map(|i| pp[s * n + i])
                    .collect(),
            );
            for i in 0..n {
                db[i] = 10. * (pp[s * n + i] / noise).log10();
            }
        }
        rows.push((t, r, db, path));
    }
    if rows.is_empty() {
        return Ok(());
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let single = rows
        .iter()
        .find(|v| v.3.file_stem().unwrap() == "064")
        .unwrap_or(&rows[rows.len() / 2]);
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 110.;
    f.raster_dpi = 180.;
    f.labels.push(Label::new(
        format!("Sanya lunar echo: {}", stamp(single.0)),
        110.,
        6.,
    ));
    f.labels.push(Label::new(
        "32 pulses; 1 km power bins; predicted Doppler removed before decoding",
        110.,
        13.,
    ));
    let mut ax = Axes::new(
        [-100., 2200.],
        [-3., 50.],
        "Slant range beyond predicted lunar leading edge (km)",
        "Power / off-Moon background (dB)",
    );
    ax.yticks = vec![0., 10., 20., 30., 40., 50.];
    let mut panel = Panel::new(Rect::new(24., 22., 188., 68.), ax);
    let n = single.1.len();
    {
        panel.push(Layer::Line(Line::new(
            (0..n).map(|i| [single.1[i], single.2[i]]).collect(),
            "#166ca0",
        )));
    }
    for (r, col) in [(0., "#333333"), (1733., "#d77416")] {
        panel.push(Layer::Line(Line::new(vec![[r, -3.], [r, 50.]], col)));
    }
    f.panels.push(panel);
    f.labels.push(Label::new(
        "Black: predicted leading edge; orange: spherical limb",
        115.,
        105.,
    ));
    f.save(p.join("single-profile-rust.png"))?;
    if rows.len() > 1 {
        let day = (rows[0].0 / 86400.).floor() * 86400.;
        let x: Vec<_> = rows.iter().map(|v| (v.0 - day) / 3600.).collect();
        let mut xe = vec![x[0] - (x[1] - x[0]) / 2.];
        xe.extend(x.windows(2).map(|v| (v[0] + v[1]) / 2.));
        xe.push(x[x.len() - 1] + (x[x.len() - 1] - x[x.len() - 2]) / 2.);
        let r = &rows[0].1;
        let re: Vec<_> = (0..=r.len()).map(|i| r[0] - 0.5 + i as f64).collect();
        let mut vals = vec![];
        for j in 0..r.len() {
            for row in &rows {
                vals.push(row.2[j]);
            }
        }
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 130.;
        f.raster_dpi = 180.;
        f.labels.push(Label::new(
            format!("Sanya lunar-echo survey: {} sampled profiles", rows.len()),
            110.,
            6.,
        ));
        let sc = f.scale(Scale::new(
            [-2., 30.],
            Normalization::Linear,
            ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
        )?);
        let mut ax = Axes::new(
            [xe[0], *xe.last().unwrap()],
            [-250., 2250.],
            "UTC, 27–28 November 2026",
            "Slant range beyond predicted leading edge (km)",
        );
        ax.xticks = vec![17., 18., 19., 20., 21., 22., 23., 24.];
        ax.xticklabels = Some(
            [
                "17:00", "18:00", "19:00", "20:00", "21:00", "22:00", "23:00", "00:00",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        );
        let mut panel = Panel::new(Rect::new(25., 16., 172., 86.), ax);
        panel.push(Layer::Pcolormesh(Field::new(xe.clone(), re, vals, sc)?));
        for y in [0., 1733.] {
            panel.push(Layer::Line(Line::new(
                vec![[xe[0], y], [*xe.last().unwrap(), y]],
                "#ffffff",
            )));
        }
        f.panels.push(panel);
        let mut bar = Colorbar::new(
            Rect::new(25., 116., 172., 2.),
            sc,
            "Decoded power / off-Moon background (dB)",
            vec![0., 10., 20., 30.],
        );
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.save(p.join("profile-survey-rust.png"))?;
    }
    println!(
        "Rendered {} Rust profiles; single {}",
        rows.len(),
        stamp(single.0)
    );
    Ok(())
}

fn folded(p: &Path) -> Result<()> {
    let mut rows = vec![];
    for e in std::fs::read_dir(p.join("profiles-rust"))? {
        let path = e?.path();
        if path.extension().and_then(|s| s.to_str()) != Some("h5") {
            continue;
        }
        let h = hdf5::File::open(&path)?;
        if !h.link_exists("folded_power") {
            continue;
        }
        let t = read_vec(&h, "utc_s")?;
        rows.push((
            t.iter().sum::<f64>() / t.len() as f64,
            read_vec(&h, "folded_power")?,
        ));
    }
    if rows.len() < 2 {
        return Ok(());
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let day = (rows[0].0 / 86400.).floor() * 86400.;
    let x: Vec<_> = rows.iter().map(|r| (r.0 - day) / 3600.).collect();
    let mut xe = vec![x[0] - (x[1] - x[0]) / 2.];
    xe.extend(x.windows(2).map(|v| (v[0] + v[1]) / 2.));
    xe.push(x[x.len() - 1] + (x[x.len() - 1] - x[x.len() - 2]) / 2.);
    let nr = 6301;
    let mut power = vec![];
    for r in 0..nr {
        for row in &rows {
            power.push(10. * row.1[r].log10());
        }
    }
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 140.;
    f.raster_dpi = 180.;
    f.labels.push(Label::new(
        "Sanya: 128 decoded profiles across the recording",
        110.,
        6.,
    ));
    let sc = f.scale(Scale::new(
        [0., 65.],
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    let mut ax = Axes::new(
        [xe[0], *xe.last().unwrap()],
        [0., 6300.],
        "UTC, 27–28 November 2026",
        "Apparent one-way range within IPP (km)",
    );
    ax.xticks = vec![17., 18., 19., 20., 21., 22., 23., 24.];
    ax.xticklabels = Some(
        [
            "17:00", "18:00", "19:00", "20:00", "21:00", "22:00", "23:00", "00:00",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect(),
    );
    let mut panel = Panel::new(Rect::new(25., 16., 173., 87.), ax);
    panel.push(Layer::Pcolormesh(Field::new(
        xe,
        (0..=nr).map(|i| i as f64 - 0.5).collect(),
        power,
        sc,
    )?));
    let g = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let gt = read_vec(&g, "utc_s")?;
    let ip = read_vec(&g, "ipp_s")?;
    for name in ["near_delay_s", "limb_delay_s"] {
        let tau = read_vec(&g, name)?;
        let mut points = vec![];
        for i in 0..gt.len() {
            let y = tau[i] % ip[i] * LIGHT / 2.;
            if let Some(prev) = points.last() {
                let prev: &[f64; 2] = prev;
                if (y - prev[1]).abs() > 300. {
                    panel.push(Layer::Line(Line::new(
                        std::mem::take(&mut points),
                        "#e88225",
                    )));
                }
            }
            points.push([(gt[i] - day) / 3600., y]);
        }
        panel.push(Layer::Line(Line::new(points, "#e88225")));
    }
    f.panels.push(panel);
    let mut cb = Colorbar::new(
        Rect::new(25., 117., 173., 2.),
        sc,
        "Decoded power (dB relative to 1 ADC unit squared)",
        vec![0., 20., 40., 60.],
    );
    cb.horizontal = true;
    f.colorbars.push(cb);
    f.labels.push(Label::new(
        "Orange: predicted leading edge and limb, folded into the recorded IPP",
        110.,
        137.,
    ));
    f.save(p.join("profile-survey-folded-rust.png"))?;
    Ok(())
}

fn range_doppler(p: &Path) -> Result<()> {
    if !p.join("range-doppler-rust.h5").exists() {
        return Ok(());
    }
    range_doppler_file(
        p,
        &p.join("range-doppler-rust.h5"),
        &p.join("range-doppler-rust.png"),
    )
}
fn range_doppler_file(_p: &Path, input: &Path, output: &Path) -> Result<()> {
    let h = hdf5::File::open(input)?;
    let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
    let d = read_vec(&h, "doppler_hz")?;
    let power = read_vec(&h, "power")?;
    let times = read_vec(&h, "utc_extent_s")?;
    let nf = d.len();
    let mut off = vec![];
    for (i, rr) in r.iter().enumerate() {
        if *rr > 1900. && *rr < 2200. {
            off.extend_from_slice(&power[i * nf..(i + 1) * nf]);
        }
    }
    let noise = median(off);
    let db: Vec<_> = power.iter().map(|v| 10. * (v / noise).log10()).collect();
    let peak = db
        .iter()
        .copied()
        .filter(|v| v.is_finite())
        .fold(f64::NEG_INFINITY, f64::max);
    println!(
        "RD peak/background {peak:.1} dB; background {noise}; {}--{}",
        stamp(times[0]),
        stamp(times[1])
    );
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 170.;
    f.raster_dpi = 180.;
    let sc = f.scale(Scale::new(
        [-3., 45.],
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    let df = d[1] - d[0];
    let de: Vec<_> = (0..=nf).map(|i| d[0] - df / 2. + i as f64 * df).collect();
    let re: Vec<_> = (0..=r.len()).map(|i| r[0] - 0.5 + i as f64).collect();
    let mut ax = Axes::new(
        if input
            .file_name()
            .unwrap()
            .to_string_lossy()
            .starts_with("map-")
        {
            [-8.1, 8.1]
        } else {
            [-6., 6.]
        },
        [-100., 2050.],
        "Doppler relative to bulk Moon (Hz)",
        "Slant range beyond predicted leading edge (km)",
    );
    ax.xticks = vec![-6., -4., -2., 0., 2., 4., 6.];
    if input
        .file_name()
        .unwrap()
        .to_string_lossy()
        .starts_with("map-")
    {
        ax.xticks = vec![-8., -4., 0., 4., 8.];
    }
    ax.yticks = vec![0., 500., 1000., 1500., 2000.];
    let mut panel = Panel::new(Rect::new(26., 24., 176., 111.), ax);
    panel.push(Layer::Pcolormesh(Field::new(de, re, db, sc)?));
    f.panels.push(panel);
    let mut cb = Colorbar::new(
        Rect::new(26., 149., 176., 2.),
        sc,
        "Power / off-Moon background (dB)",
        vec![0., 15., 30., 45.],
    );
    cb.horizontal = true;
    f.colorbars.push(cb);
    f.labels.push(Label::new(
        "1 km nominal range resolution; 0.02 Hz power bins; bulk motion removed",
        112.,
        168.,
    ));
    f.heading(
        "Sanya: ten-minute unfocused lunar range–Doppler map",
        Some(&format!("{} to {}", stamp(times[0]), stamp(times[1]))),
    )?;
    f.save(output)?;
    Ok(())
}
