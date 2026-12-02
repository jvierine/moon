//! Combine a patch's looks, dropping looks whose range-Doppler mapping is ill-posed at a cell.
//!
//! combine-looks SECTOR_STATES_H5 OUT_DIR PATCH_H5... --min-sep KM [--min-looks N] [--png]
//! combine-looks SECTOR_STATES_H5 --scan CENTRES_H5 [--look-seconds L] [--within KM]
//! combine-looks SECTOR_STATES_H5 --coverage OUT [--min-sep KM] [--min-looks N] [--look-seconds L] [--no-heading]
//!
//! A point q and its mirror across a look's Doppler equator (the plane q . w = 0, w = u x du/dt,
//! u the Moon-fixed unit line of sight) have the same delay and Doppler in that look. Far from
//! the equator the mirror energy is defocused by the imaging; close to it the two points
//! coincide and the look cannot tell the hemispheres apart. For every cell, looks in which the
//! cell lies closer than KM (R |q . w| / |w|, evaluated at the look's mid-time) to that look's
//! Doppler equator are dropped and the remaining looks are averaged in linear power (mean, not
//! median). Cells with fewer than N usable looks (default 3) are left empty. The output
//! OUT_DIR/NAME.h5 has normalized_look_power with one plane (the combined mean, NaN where
//! empty), looks_used per cell, the separation threshold and the patch axes; --png also renders
//! the combined image next to the map of looks used.
//! --scan lists the centres (lon_deg, lat_deg from make-centres) whose distance to the Doppler
//! equator is below --within (default 60 km) in at least one look of L seconds (default 3600),
//! with the per-look distances.
//! --coverage maps, on a 0.25 degree grid over the near side, how many looks keep each point at
//! least KM (default 100) from their Doppler equator while it is visible (incidence cosine above
//! 0.0175 at the look mid-time); points with fewer than N such looks (default 2) cannot be mapped
//! from this night. Prints the mappable fraction of the visible area.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;
const EPOCH: &str = "2026-11-27T16:51:58.952250Z";
const SPAN_S: f64 = 14400.;

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Moon-fixed unit lines of sight at the 10-minute block midpoints.
fn units(path: &str) -> Result<Vec<[f64; 3]>> {
    Ok(read_vec(&hdf5::File::open(path)?, "mid_frames")?
        .chunks_exact(36)
        .map(|v| {
            let u = Frame { data: v.try_into().unwrap() }.view();
            let n = dot(u, u).sqrt();
            u.map(|x| x / n)
        })
        .collect())
}

/// Unit apparent rotation axis w / |w| (w = u x du/dt) at seconds t after the epoch.
fn axis(units: &[[f64; 3]], t: f64) -> [f64; 3] {
    let x = (t / 600. - 0.5).clamp(0., (units.len() - 1) as f64 - 1e-9);
    let b = x as usize;
    let f = x - b as f64;
    let u: [f64; 3] = [0, 1, 2].map(|k| units[b][k] * (1. - f) + units[b + 1][k] * f);
    let du = [0, 1, 2].map(|k| (units[b + 1][k] - units[b][k]) / 600.);
    let w = cross(u, du);
    let n = dot(w, w).sqrt();
    w.map(|x| x / n)
}

fn unit_at(lon: f64, lat: f64) -> [f64; 3] {
    let (lo, la) = (lon.to_radians(), lat.to_radians());
    [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
}

fn scan(a: &[String]) -> Result<()> {
    let mut a = a.to_vec();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let len: f64 = take("--look-seconds").map(|s| s.parse()).transpose()?.unwrap_or(3600.);
    let within: f64 = take("--within").map(|s| s.parse()).transpose()?.unwrap_or(60.);
    let u = units(&a[1])?;
    let h = hdf5::File::open(&a[3])?;
    let (lon, lat) = (read_vec(&h, "lon_deg")?, read_vec(&h, "lat_deg")?);
    let nlooks = ((SPAN_S - len) / (0.5 * len)).floor() as usize + 1;
    let ax: Vec<[f64; 3]> = (0..nlooks).map(|k| axis(&u, 0.5 * len * k as f64 + 0.5 * len)).collect();
    for (i, (&lo, &la)) in lon.iter().zip(&lat).enumerate() {
        let q = unit_at(lo, la);
        let d: Vec<f64> = ax.iter().map(|w| R * dot(q, *w).abs()).collect();
        if d.iter().cloned().fold(f64::MAX, f64::min) < within {
            println!("{i:5} {lo:8.2} {lat:7.2}  {}", d.iter().map(|v| format!("{v:5.0}")).collect::<Vec<_>>().join(" "), lat = la);
        }
    }
    Ok(())
}

fn coverage(a: &[String]) -> Result<()> {
    let mut a = a.to_vec();
    let heading = !a.iter().any(|v| v == "--no-heading");
    a.retain(|v| v != "--no-heading");
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let min_sep: f64 = take("--min-sep").map(|s| s.parse()).transpose()?.unwrap_or(100.);
    let min_looks: usize = take("--min-looks").map(|s| s.parse()).transpose()?.unwrap_or(2);
    let len: f64 = take("--look-seconds").map(|s| s.parse()).transpose()?.unwrap_or(3600.);
    let out = take("--coverage").ok_or_else(|| anyhow::anyhow!("--coverage OUT_PNG"))?;
    let u = units(&a[1])?;
    let nlooks = ((SPAN_S - len) / (0.5 * len)).floor() as usize + 1;
    let mids: Vec<f64> = (0..nlooks).map(|k| 0.5 * len * k as f64 + 0.5 * len).collect();
    let ax: Vec<[f64; 3]> = mids.iter().map(|&t| axis(&u, t)).collect();
    let view: Vec<[f64; 3]> = mids.iter().map(|&t| u[((t / 600.) as usize).min(u.len() - 1)]).collect();
    let (step, lo0, lo1) = (0.25, -100., 100.);
    let (nx, ny) = (((lo1 - lo0) / step) as usize, (180. / step) as usize);
    let mut count = vec![f64::NAN; nx * ny];
    let (mut visible, mut mappable) = (0f64, 0f64);
    for j in 0..ny {
        let lat = 90. - (j as f64 + 0.5) * step;
        for i in 0..nx {
            let lon = lo0 + (i as f64 + 0.5) * step;
            let q = unit_at(lon, lat);
            if !view.iter().any(|v| dot(q, *v) > 0.0175) {
                continue;
            }
            let m = (0..nlooks).filter(|&k| dot(q, view[k]) > 0.0175 && R * dot(q, ax[k]).abs() >= min_sep).count();
            count[j * nx + i] = m as f64;
            let area = lat.to_radians().cos();
            visible += area;
            if m >= min_looks {
                mappable += area;
            }
        }
    }
    println!("min-sep {min_sep} km, min-looks {min_looks}: {:.1} % of the visible area mappable", 100. * mappable / visible);
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 9. });
    fig.width_mm = 170.;
    fig.height_mm = 116.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([0., nlooks as f64], Normalization::Linear, power_colormap())?);
    let xe: Vec<f64> = (0..=nx).map(|i| lo0 + i as f64 * step).collect();
    let ye: Vec<f64> = (0..=ny).map(|j| -90. + j as f64 * step).collect();
    let flipped: Vec<f64> = (0..ny).rev().flat_map(|j| count[j * nx..(j + 1) * nx].to_vec()).map(|v| if v.is_finite() { v } else { -0.5 }).collect();
    let mut ax_ = Axes::new([lo0, lo1], [-90., 90.], "Longitude (deg)", "Latitude (deg)");
    ax_.xticks = (-4..=4).map(|v| 25. * v as f64).collect();
    ax_.yticks = (-3..=3).map(|v| 30. * v as f64).collect();
    let mut panel = Panel::new(Rect::new(18., 18., 140., 70.), ax_);
    panel.push(Layer::Pcolormesh(Field::new(xe, ye, flipped, sc)?));
    fig.panels.push(panel);
    let mut bar = Colorbar::new(Rect::new(18., 97., 140., 2.), sc, format!("Looks at least {min_sep:.0} km from their Doppler equator"), (0..=nlooks).map(|v| v as f64).collect());
    bar.horizontal = true;
    fig.colorbars.push(bar);
    if heading {
        fig.heading(
            "Doppler-equator coverage, 27 November".to_string(),
            Some(&format!("{nlooks} looks of {:.0} min; {:.0}\\% of the visible area has at least {min_looks}", len / 60., 100. * mappable / visible)),
        )?;
    } else {
        for p in fig.panels.iter_mut() {
            p.rect.y -= 12.;
        }
        for c in fig.colorbars.iter_mut() {
            c.rect.y -= 12.;
        }
        fig.height_mm -= 12.;
    }
    fig.save(&out)?;
    Ok(())
}

fn combine(a: &[String]) -> Result<()> {
    let mut a = a.to_vec();
    let png = a.iter().any(|v| v == "--png");
    a.retain(|v| v != "--png");
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let min_sep: f64 = take("--min-sep").ok_or_else(|| anyhow::anyhow!("--min-sep KM is required"))?.parse()?;
    let min_looks: usize = take("--min-looks").map(|s| s.parse()).transpose()?.unwrap_or(3);
    ensure!(a.len() >= 4, "usage: combine-looks SECTOR_STATES_H5 OUT_DIR PATCH_H5... --min-sep KM [--min-looks N] [--png]");
    let u = units(&a[1])?;
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    let out = Path::new(&a[2]);
    std::fs::create_dir_all(out)?;
    for path in &a[3..] {
        let h = hdf5::File::open(path)?;
        let ds = h.dataset("normalized_look_power")?;
        let s = ds.shape();
        let (looks, n) = (s[0], s[1]);
        let p = ds.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let ax: Vec<[f64; 3]> = utc.chunks_exact(2).map(|w| axis(&u, 0.5 * (w[0] + w[1]) - epoch)).collect();
        let (lo, la) = (c[0].to_radians(), c[1].to_radians());
        let up = unit_at(c[0], c[1]);
        let eb = [-lo.sin(), lo.cos(), 0.];
        let nb = [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()];
        let mut power = vec![f64::NAN; n * n];
        let mut used = vec![0u8; n * n];
        for j in 0..n {
            for i in 0..n {
                let (x, y) = (east[i], east[j]);
                let r = x.hypot(y);
                let th = r / R;
                let sc = if r > 0. { th.sin() / r } else { 0. };
                let q: [f64; 3] = [0, 1, 2].map(|k| th.cos() * up[k] + sc * (x * eb[k] + y * nb[k]));
                let (mut s, mut m) = (0., 0usize);
                for (k, w) in ax.iter().enumerate() {
                    let v = p[k * n * n + j * n + i];
                    if R * dot(q, *w).abs() >= min_sep && v.is_finite() && v > 0. {
                        s += v;
                        m += 1;
                    }
                }
                used[j * n + i] = m as u8;
                if m >= min_looks {
                    power[j * n + i] = s / m as f64;
                }
            }
        }
        let name = Path::new(path).file_stem().unwrap().to_string_lossy().to_string();
        let f = hdf5::File::create(out.join(format!("{name}.h5")))?;
        f.new_dataset::<f64>().shape((1, n, n)).create("normalized_look_power")?.write_raw(&power)?;
        f.new_dataset::<u8>().shape((n, n)).create("looks_used")?.write_raw(&used)?;
        save_vec(&f, "east_km", &east)?;
        save_vec(&f, "north_km", &read_vec(&h, "north_km")?)?;
        save_vec(&f, "centre_lon_lat_deg", &c)?;
        save_vec(&f, "utc_look_start_end_s", &utc)?;
        save_vec(&f, "min_separation_km", &[min_sep])?;
        save_vec(&f, "min_looks", &[min_looks as f64])?;
        text(&f, "processing", &format!("Per-cell linear mean of the looks in which the cell is at least {min_sep} km from that look's Doppler equator (plane q . w = 0, w = u x du/dt at the look mid-time); cells with fewer than {min_looks} such looks are NaN. Source: {path}"))?;
        let empty = power.iter().filter(|v| !v.is_finite()).count();
        let dropped: usize = used.iter().map(|&m| looks - m as usize).sum();
        println!("{name}: {looks} looks; {:.1} % of look-cells dropped; {:.1} % of cells empty", 100. * dropped as f64 / (looks * n * n) as f64, 100. * empty as f64 / (n * n) as f64);
        if png {
            render(&out.join(format!("{name}.png")), &power, &used, &east, &c, looks, min_sep)?;
        }
    }
    Ok(())
}

fn render(path: &Path, power: &[f64], used: &[u8], east: &[f64], c: &[f64], looks: usize, min_sep: f64) -> Result<()> {
    let n = east.len();
    let db: Vec<f64> = power.iter().map(|v| if v.is_finite() { 10. * v.log10() } else { f64::NAN }).collect();
    let mut fin: Vec<f64> = db.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "too few combined cells");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let d = east[1] - east[0];
    let edges: Vec<f64> = (0..=n).map(|i| east[0] - 0.5 * d + i as f64 * d).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 220., font_pt: 9. });
    fig.width_mm = 220.;
    fig.height_mm = 142.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let sl = fig.scale(Scale::new([0., looks as f64], Normalization::Linear, power_colormap())?);
    let span = edges[n] - edges[0];
    let st = [10., 20., 25., 50.].into_iter().find(|s| span / s <= 7.).unwrap_or(100.);
    let ticks: Vec<f64> = ((edges[0] / st).ceil() as i32..=(edges[n] / st).floor() as i32).map(|i| i as f64 * st).collect();
    for (k, (data, scale, x0)) in [(shown, sc, 16.), (used.iter().map(|&m| m as f64).collect::<Vec<_>>(), sl, 124.)].into_iter().enumerate() {
        let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", if k == 0 { "North (km)" } else { "" });
        ax.xticks = ticks.clone();
        ax.yticks = ticks.clone();
        let mut panel = Panel::new(Rect::new(x0, 27., 90., 90.), ax);
        panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges.clone(), data, scale)?));
        fig.panels.push(panel);
    }
    let pt = {
        let s = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
        (((lo - med) / s).ceil() as i32..=((hi - med) / s).floor() as i32).map(|i| i as f64 * s).collect()
    };
    let mut bar = Colorbar::new(Rect::new(16., 127., 90., 2.), sc, "Power relative to median (dB)".to_string(), pt);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let mut bar = Colorbar::new(Rect::new(124., 127., 90., 2.), sl, "Looks used".to_string(), (0..=looks).map(|v| v as f64).collect());
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let (lon, lat) = ((c[0] + 180.).rem_euclid(360.) - 180., c[1]);
    let place = format!("{:.1}° {}, {:.1}° {}", lat.abs(), if lat < 0. { "S" } else { "N" }, lon.abs(), if lon < 0. { "W" } else { "E" });
    fig.heading(
        format!("{place}: mean of unambiguous looks"),
        Some(&format!("Looks dropped where the cell is within {min_sep:.0} km of the look's Doppler equator; {:.0} m cells", 1e3 * d)),
    )?;
    fig.save(path)?;
    Ok(())
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.iter().any(|v| v == "--coverage") {
        return coverage(&a);
    }
    if a.iter().any(|v| v == "--scan") {
        let mut b = a.clone();
        let i = b.iter().position(|v| v == "--scan").unwrap();
        let centres = b.remove(i + 1);
        b.remove(i);
        b.insert(2, String::new());
        b.insert(3, centres);
        return scan(&b);
    }
    combine(&a)
}
