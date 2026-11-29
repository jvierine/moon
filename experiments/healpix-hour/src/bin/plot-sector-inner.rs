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
    if a.get(2).map(String::as_str) == Some("--collect-percentiles") {
        let mut values = Vec::new();
        for i in 0..24 {
            let h = hdf5::File::open(p.join(format!("frame-{i:03}.h5")))?;
            values.extend(read_vec(&h, "values")?);
        }
        values.sort_unstable_by(f64::total_cmp);
        anyhow::ensure!(!values.is_empty(), "no Moon pixels");
        println!(
            "{} {}",
            values[values.len() / 100],
            values[99 * values.len() / 100]
        );
        return Ok(());
    }
    if a.get(2).map(String::as_str) == Some("--paired") {
        return paired_sector(p, a[3].parse()?, Path::new(&a[4]));
    }
    if a.get(2).map(String::as_str) == Some("--audit") {
        let geometry = hdf5::File::open(p.join("geometry-rust.h5"))?;
        let gt = read_vec(&geometry, "utc_s")?;
        let gc = read_vec(&geometry, "center_delay_s")?;
        let gn = read_vec(&geometry, "near_delay_s")?;
        let law = hdf5::File::open(&a[3])?;
        let nodes = read_vec(&law, "parameters")?;
        let reference = scatter::law(45., &nodes);
        let interpolate = |y: &[f64], t: f64| {
            let k = gt
                .partition_point(|v| *v < t)
                .saturating_sub(1)
                .min(gt.len() - 2);
            let f = (t - gt[k]) / (gt[k + 1] - gt[k]);
            y[k] + f * (y[k + 1] - y[k])
        };
        let mut summary = Vec::new();
        let mut profiles = Vec::new();
        for frame in 0..24 {
            let h = hdf5::File::open(p.join(format!("animation-native-limb/map-{frame:03}.h5")))?;
            let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
            let d = read_vec(&h, "doppler_hz")?;
            let power = read_vec(&h, "power")?;
            let ts = read_vec(&h, "utc_extent_s")?;
            let mid = (ts[0] + ts[1]) * 0.5;
            let noise = reference_noise(&h, &r, d.len(), &power)?;
            let area = lunar_areas(&p, &h, &r, &d)?;
            let distance = interpolate(&gc, mid) * LIGHT / 2.;
            let leading = interpolate(&gn, mid) * LIGHT / 2.;
            let limb = (distance * distance - 1737.4f64.powi(2)).sqrt() - leading;
            let mut total = 0.;
            let mut total_area = 0.;
            let mut density = Vec::new();
            let mut edge = 0f64;
            for (k, rr) in r.iter().enumerate() {
                let range = leading + rr;
                let mu = (((distance - range) * (distance + range) - 1737.4f64.powi(2))
                    / (2. * 1737.4 * range))
                    .clamp(0., 1.);
                let gain = reference / scatter::law(mu.acos().to_degrees().clamp(3., 90.), &nodes);
                let row = &power[k * d.len()..(k + 1) * d.len()];
                let integrated = row.iter().filter(|v| v.is_finite()).sum::<f64>() / d.len() as f64;
                profiles.push(integrated / (noise * gain));
                if *rr > 1600. && integrated / (noise * gain) > 1.5 {
                    edge = *rr;
                }
                if *rr < 200. || *rr > 1400. {
                    continue;
                }
                for (j, v) in row.iter().enumerate() {
                    let ar = area[k * d.len() + j];
                    if ar > 1. && v.is_finite() {
                        let excess = v - noise * gain;
                        total += excess;
                        total_area += ar;
                        if excess > 0. {
                            density.push(excess / ar);
                        }
                    }
                }
            }
            let med = median(density);
            println!("{frame:02} UTC{:.3} noise{noise:.4} mean_density{:.4} median_density{med:.4} limb{limb:.3} edge{edge:.1}",mid.rem_euclid(86400.)/3600.,total/total_area);
            summary.extend([mid, noise, total / total_area, med, limb, edge]);
        }
        let out = hdf5::File::create(p.join("rd-brightness-audit.h5"))?;
        out.new_dataset::<f64>()
            .shape((24, 6))
            .create("summary")?
            .write_raw(&summary)?;
        out.new_dataset::<f64>()
            .shape((24, 2351))
            .create("range_power_over_noise")?
            .write_raw(&profiles)?;
        text(&out,"columns","UTC seconds, unscaled noise, total excess power / summed area for range200..1400km, median positive excess power/area, predicted limb km, last range with Doppler-mean power/noise>1.5")?;
        return Ok(());
    }
    if a.get(2).map(String::as_str) == Some("--moon-iqr") {
        let mut moon = Vec::new();
        for i in 0..24 {
            let h = hdf5::File::open(p.join(format!("map-{i:03}.h5")))?;
            let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
            let doppler = read_vec(&h, "doppler_hz")?;
            let power = read_vec(&h, "power")?;
            let noise = reference_noise(&h, &r, doppler.len(), &power)?;
            let areas = lunar_areas(&p, &h, &r, &doppler)?;
            for (v, area) in power.into_iter().zip(areas) {
                if area > 0. && v.is_finite() && v > 0. {
                    moon.push(10. * (v / (noise * area)).log10());
                }
            }
        }
        moon.sort_unstable_by(f64::total_cmp);
        anyhow::ensure!(!moon.is_empty(), "empty lunar IQR mask");
        println!(
            "{:.4} {:.4}",
            moon[moon.len() / 100],
            moon[99 * moon.len() / 100]
        );
        return Ok(());
    }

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
fn reference_noise(h: &hdf5::File, r: &[f64], nf: usize, power: &[f64]) -> Result<f64> {
    let mut off = vec![];
    for (i, rr) in r.iter().enumerate() {
        if *rr > 1900. && *rr < 2200. {
            off.extend_from_slice(&power[i * nf..(i + 1) * nf]);
        }
    }
    Ok(median(off)
        / if h.link_exists("off_moon_power_gain") {
            read_vec(h, "off_moon_power_gain")?[0]
        } else {
            1.
        })
}
fn lunar_areas(root: &Path, h: &hdf5::File, ranges: &[f64], doppler: &[f64]) -> Result<Vec<f64>> {
    let root = if root.join("geometry-rust.h5").exists() {
        root
    } else {
        root.parent().unwrap()
    };
    let geometry = hdf5::File::open(root.join("geometry-rust.h5"))?;
    let motion = hdf5::File::open(root.join("equator-motion.h5"))?;
    let times = read_vec(h, "utc_extent_s")?;
    let mid = (times[0] + times[1]) * 0.5;
    let gtime = read_vec(&geometry, "utc_s")?;
    let centre = read_vec(&geometry, "center_delay_s")?;
    let leading = read_vec(&geometry, "near_delay_s")?;
    let interpolate = |x: &[f64], y: &[f64], t: f64| {
        let k = x
            .partition_point(|v| *v < t)
            .saturating_sub(1)
            .min(x.len() - 2);
        let f = ((t - x[k]) / (x[k + 1] - x[k])).clamp(0., 1.);
        y[k] + f * (y[k + 1] - y[k])
    };
    let d = interpolate(&gtime, &centre, mid) * LIGHT / 2.;
    let front = interpolate(&gtime, &leading, mid) * LIGHT / 2.;
    let hour = mid.rem_euclid(86400.) / 3600.;
    let halfspan = interpolate(
        &read_vec(&motion, "utc_hour")?,
        &read_vec(&motion, "full_doppler_width_hz")?,
        hour,
    ) / 2.;
    let radius = 1737.4;
    let limb = (d * d - radius * radius).sqrt();
    let df = doppler[1] - doppler[0];
    let mut areas = Vec::with_capacity(ranges.len() * doppler.len());
    for &rr in ranges {
        let lo = (front + rr - 0.5).max(d - radius);
        let hi = (front + rr + 0.5).min(limb);
        for &fd in doppler {
            let mut area = 0.;
            if hi > lo {
                let dr = (hi - lo) / 16.;
                for k in 0..16 {
                    let r = lo + (k as f64 + 0.5) * dr;
                    let mu = ((d - r) * (d + r) + radius * radius) / (2. * d * radius);
                    let width = halfspan * (1. - mu * mu).max(0.).sqrt();
                    if width > 0. {
                        let angle = |f: f64| (f / width).clamp(-1., 1.).asin();
                        area +=
                            2. * radius * r / d * dr * (angle(fd + df / 2.) - angle(fd - df / 2.));
                    }
                }
            }
            areas.push(area);
        }
    }
    if std::env::var_os("LUNAR_LIMB_EXTEND").is_some() {
        let boundary = limb - front;
        for j in 0..doppler.len() {
            if let Some(k) = (0..ranges.len())
                .rev()
                .find(|k| ranges[*k] <= boundary && areas[*k * doppler.len() + j] > 0.)
            {
                let last = areas[k * doppler.len() + j];
                for (i, rr) in ranges.iter().enumerate() {
                    if *rr > boundary && *rr <= boundary + 50. {
                        areas[i * doppler.len() + j] = last;
                    }
                }
            }
        }
    }
    Ok(areas)
}
fn range_doppler_file(p: &Path, input: &Path, output: &Path) -> Result<()> {
    let h = hdf5::File::open(input)?;
    let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
    let d = read_vec(&h, "doppler_hz")?;
    let power = read_vec(&h, "power")?;
    let times = read_vec(&h, "utc_extent_s")?;
    let nf = d.len();
    let noise = reference_noise(&h, &r, nf, &power)?;
    let areal = std::env::var_os("LUNAR_RD_AREA").is_some();
    let db: Vec<_> = if areal {
        let areas = lunar_areas(p, &h, &r, &d)?;
        power
            .iter()
            .zip(areas)
            .map(|(v, a)| 10. * (v / (noise * if a > 0. { a } else { 1. })).log10())
            .collect()
    } else {
        power.iter().map(|v| 10. * (v / noise).log10()).collect()
    };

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
    let limits = if let Ok(v) = std::env::var("LUNAR_RD_IQR") {
        let m: Vec<f64> = v
            .split_whitespace()
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?;
        anyhow::ensure!(m.len() == 2 && m[0] < m[1], "invalid lunar IQR");
        [m[0], m[1]]
    } else {
        [-3., 45.]
    };
    let sc = f.scale(Scale::new(
        limits,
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
        [
            -100.,
            if std::env::var_os("LUNAR_LIMB_EXTEND").is_some() {
                1783.
            } else {
                2050.
            },
        ],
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
        if areal {
            "Power density re background per square km (dB)"
        } else {
            "Power / off-Moon background (dB)"
        },
        if limits == [-3., 45.] {
            vec![0., 15., 30., 45.]
        } else {
            (limits[0].ceil() as i32..=limits[1].floor() as i32)
                .step_by(2)
                .map(f64::from)
                .collect()
        },
    );
    cb.horizontal = true;
    f.colorbars.push(cb);
    f.labels.push(Label::new(
        "1 km display bins; 0.02 Hz power bins; bulk motion removed",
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
fn paired_sector(p: &Path, frame: usize, output: &Path) -> Result<()> {
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 255.;
    fig.height_mm = 172.;
    fig.raster_dpi = 180.;
    let limits = if let Ok(v) = std::env::var("LUNAR_SECTOR_LIMITS") {
        let v: Vec<f64> = v
            .split_whitespace()
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?;
        [v[0], v[1]]
    } else {
        [4.7664, 17.0558]
    };
    let mut quantiles = Vec::new();

    let scale = fig.scale(Scale::new(
        limits,
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    let mut stamp_text = String::new();
    for (branch, name) in ["north", "south"].iter().enumerate() {
        let h = hdf5::File::open(p.join(format!("sector-focused-inner-{name}/map-{frame:03}.h5")))?;
        let r = read_vec(&h, "range_from_predicted_leading_edge_km")?;
        let d = read_vec(&h, "doppler_hz")?;
        let power = read_vec(&h, "power")?;
        let sector = read_vec(&h, "focused_sector")?;
        let times = read_vec(&h, "utc_extent_s")?;
        stamp_text = format!("{} to {}", stamp(times[0]), stamp(times[1]));
        let noise = reference_noise(&h, &r, d.len(), &power)?;
        let area = lunar_areas(p, &h, &r, &d)?;
        let focus = sector[0];
        let lo = d.partition_point(|x| *x < focus - 0.75);
        let hi = d.partition_point(|x| *x < focus + 0.75);
        let ylo = r.partition_point(|x| *x < 600.);
        let yhi = r.partition_point(|x| *x < 1400.);
        let mut values = Vec::new();
        for k in ylo..yhi {
            for j in lo..hi {
                let a = area[k * d.len() + j];
                let v = power[k * d.len() + j];
                if a > 0. && v.is_finite() && v > 0. {
                    quantiles.push(10. * (v / (noise * a)).log10());
                }
                values.push(if a > 0. && v.is_finite() && v > 0. {
                    10. * (v / (noise * a)).log10()
                } else {
                    limits[0]
                });
            }
        }
        let df = d[1] - d[0];
        let edges: Vec<_> = (lo..=hi)
            .map(|j| d[lo] - df * 0.5 + (j - lo) as f64 * df)
            .collect();
        let redges: Vec<_> = (ylo..=yhi)
            .map(|j| r[ylo] - 0.5 + (j - ylo) as f64)
            .collect();
        let mut axes = Axes::new(
            [focus - 0.75, focus + 0.75],
            [600., 1400.],
            "Doppler relative to bulk Moon (Hz)",
            if branch == 0 {
                "Range behind leading edge (km)"
            } else {
                ""
            },
        );
        axes.xticks = [-0.5, 0., 0.5]
            .iter()
            .map(|v| ((focus + v) * 100.).round() / 100.)
            .collect();
        axes.yticks = vec![600., 800., 1000., 1200., 1400.];
        let mut panel = Panel::new(Rect::new(25. + branch as f64 * 122., 23., 96., 96.), axes);
        panel.push(Layer::Pcolormesh(Field::new(edges, redges, values, scale)?));
        let rectangle = vec![
            [focus - 0.25, 900.],
            [focus + 0.25, 900.],
            [focus + 0.25, 1100.],
            [focus - 0.25, 1100.],
            [focus - 0.25, 900.],
        ];
        let mut outline = Line::new(rectangle.clone(), "#000000");
        outline.width_pt = 2.0;
        panel.push(Layer::Line(outline));
        let mut outline = Line::new(rectangle, "#ffffff");
        outline.width_pt = 0.8;
        panel.push(Layer::Line(outline));
        fig.panels.push(panel);
        fig.labels.push(Label::new(
            format!(
                "{} focus; centre {:.3} Hz",
                if branch == 0 { "North" } else { "South" },
                focus
            ),
            73. + branch as f64 * 122.,
            8.,
        ));
    }
    let mut bar = Colorbar::new(
        Rect::new(25., 138., 218., 2.),
        scale,
        "Normalized power density (dB)",
        (limits[0].ceil() as i32..=limits[1].floor() as i32)
            .filter(|v| v % 2 == 0)
            .map(f64::from)
            .collect(),
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.labels.push(Label::new(stamp_text, 134., 166.));
    if std::env::var_os("LUNAR_SECTOR_STATS").is_some() {
        let h = hdf5::File::create(output)?;
        save_vec(&h, "values", &quantiles)?;
        return Ok(());
    }
    fig.save(output)?;
    Ok(())
}
