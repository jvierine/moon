//! Opposite-hemisphere leakage in a patch: model it from the map of the mirror region and remove it.
//!
//! hemi-leak SECTOR_STATES_H5 PATCH_H5 --bounds [--samples N]
//!   Prints the longitude/latitude box (degrees, with a 0.5 degree margin) that the mirror points of
//!   the patch sweep through during its looks, for building the mirror-region map.
//! hemi-leak SECTOR_STATES_H5 PATCH_H5 MIRROR_MAP_H5 OUT_H5 [--samples N] [--png PREFIX]
//!
//! In a look, the echo at surface point x arrives with the same delay and Doppler as the echo of
//! its mirror point m(t) = x - 2 (x . w) w, the reflection across the Doppler-equator plane (w the
//! unit apparent rotation axis u x du/dt at time t). As w turns during the look, m(t) moves, so a
//! bright mirror feature is smeared into a line traced by its reflection. A mirror feature adds to
//! the focused power at x coherently only while m(t) stays within one resolution cell, so its
//! contribution grows with the square of that dwell time, which is inversely proportional to the
//! speed v of m(t):  L_k(x) = sum_j h_j^2 s(m_kj(x)) dt / max(v_kj, v_min)  (up to a constant,
//! absorbed by the fitted scale; v_min = 0.125 km over the look length caps it at the Doppler
//! equator, where the mirror point stands still).
//! s is read from MIRROR_MAP_H5 (a mosaic power_db raster without the area correction, the same
//! normalisation as the patches; the incidence of x and m(t) is the same since their delay is).
//! The mirror map holds the plain look mean there, so the model is first order.
//! Terrain: moving along w keeps delay and Doppler fixed, so with LOLA heights (LOLA_DEM_DIR set)
//! the cell is placed on the LOLA surface and its mirror point is where the line through the
//! reflection along w meets the LOLA surface (two iterations); without it, both lie on a sphere.
//! The leakage scale a is fitted by least squares from the look-to-look differences, where the
//! surface term cancels: y_k - ybar = a (L_k - Lbar). Each look is then corrected, y_k - a L_k
//! (floored at 1 percent of the look mean), and the corrected looks are averaged. Reports the mean
//! look-to-look spread of log power before and after (speckle sets its floor). OUT_H5 holds the
//! corrected looks in the patch layout, the leakage model, the fitted scale and the spreads.
//! --png writes PREFIX-before.png, PREFIX-model.png and PREFIX-after.png (look means).
use anyhow::{ensure, Result};
use lunar_sar::{terrain::Terrain, *};
use std::path::Path;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::*;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let m: usize = take("--samples").map(|s| s.parse()).transpose()?.unwrap_or(600);
    // Time weighting of the mirror reflectivity: "h" (Hann), "h2" (Hann squared, the stationary-
    // phase form: each mirror feature adds in proportion to 1 / its speed), or "h2v" (h^2 / speed
    // per sample, i.e. 1 / speed^2 per feature).
    let weight = take("--weight").unwrap_or_else(|| "h2".into());
    ensure!(["h", "h2", "h2v"].contains(&weight.as_str()), "--weight h|h2|h2v");
    let png = take("--png");
    // Residual Doppler error at the moment of each mirror match: f_err(t) = sign / (2 pi) d/dt of
    // (phi - phi smoothed over --phase-smooth seconds; 0 keeps all of phi), phi the focusing phase
    // correction (utc_s, phase_rad). The mirror point is moved along the iso-delay Doppler gradient
    // by -f_err / |grad f| so its Doppler, f_x - f_err, matches the focused cell.
    // --delta LON,LAT[,OUT_H5]: predicted leakage track in the patch of one opposite-hemisphere
    // point scatterer: per look and time sample, the surface point with the scatterer's delay and
    // Doppler, x(t) = mirror of p across the plane at t (on the terrain), with its Hann^2 weight.
    let delta = take("--delta");
    // --map-smooth-km S: Gaussian-smooth the mirror-region map first, so only its diffuse part
    // is modelled (compact bright features, which make sharp streaks, are handled elsewhere).
    let map_smooth: Option<f64> = take("--map-smooth-km").map(|s| s.parse()).transpose()?;
    let fixed_scale: Option<f64> = take("--scale").map(|s| s.parse()).transpose()?;
    let phase = take("--phase");
    let phase_sign: f64 = take("--phase-sign").map(|s| s.parse()).transpose()?.unwrap_or(1.);
    let phase_smooth: f64 = take("--phase-smooth").map(|s| s.parse()).transpose()?.unwrap_or(900.);
    let bounds = a.iter().any(|v| v == "--bounds");
    a.retain(|v| v != "--directions");
    a.retain(|v| v != "--bounds");
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    ensure!(a.len() >= 3, "usage: hemi-leak SECTOR_STATES_H5 PATCH_H5 (--bounds | MIRROR_MAP_H5 OUT_H5) [--samples N] [--png PREFIX]");
    let view = View::open(&a[1])?;
    let pa = Patch::open(&a[2], epoch)?;
    let (n, looks) = (pa.n, pa.looks);
    if bounds {
        let (mut lo0, mut lo1, mut la0, mut la1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
        for &(t0, t1) in &pa.times {
            for (t, _) in samples(t0, t1, 24) {
                let w = view.axis(t);
                for j in (0..n).step_by(40) {
                    for i in (0..n).step_by(40) {
                        let (lo, la) = lonlat(reflect(pa.point(i, j), w));
                        lo0 = lo0.min(lo);
                        lo1 = lo1.max(lo);
                        la0 = la0.min(la);
                        la1 = la1.max(la);
                    }
                }
            }
        }
        println!("{:.2} {:.2} {:.2} {:.2}", lo0 - 0.5, lo1 + 0.5, (la0 - 0.5).max(-90.), (la1 + 0.5).min(90.));
        return Ok(());
    }
    if a.len() == 3 && a.iter().any(|v| v == "--directions") || std::env::args().any(|v| v == "--directions") {
        // Predicted streak direction at the patch centre: the path of the reflection of the
        // centre's mirror point (fixed at the look mid-time) as the plane turns.
        for (k, &(t0, t1)) in pa.times.iter().enumerate() {
            let tm = 0.5 * (t0 + t1);
            let c = pa.point(n / 2, n / 2);
            let p = reflect(c, view.axis(tm));
            let (a1, b1) = (reflect(p, view.axis(tm - 60.)), reflect(p, view.axis(tm + 60.)));
            let d = [0, 1, 2].map(|q| b1[q] - a1[q]);
            let (de, dn) = (dot(d, pa.eb), dot(d, pa.nb));
            let ang = dn.atan2(de).to_degrees();
            println!("look {}: streak direction {:.1} deg from east (mod 180: {:.1}); mirror point lon {:.2} lat {:.2}; speed {:.3} km/min", k + 1, ang, ang.rem_euclid(180.), lonlat(p).0, lonlat(p).1, R * dot(d, d).sqrt() / 2.);
        }
        return Ok(());
    }
    if let Some(spec) = &delta {
        let v: Vec<&str> = spec.split(',').collect();
        let (lo, la): (f64, f64) = (v[0].parse()?, v[1].parse()?);
        let terrain = match std::env::var_os("LOLA_DEM_DIR") {
            Some(d) => Some(Terrain::open(Path::new(&d))?),
            None => None,
        };
        let terrain = terrain.as_ref();
        let (lr, br) = (lo.to_radians(), la.to_radians());
        let u = [br.cos() * lr.cos(), br.cos() * lr.sin(), br.sin()];
        let p = match terrain {
            Some(t) => t.point(u.map(|v| R * v)),
            None => u.map(|v| R * v),
        };
        let mut rows: Vec<f64> = Vec::new();
        for (k, &(t0, t1)) in pa.times.iter().enumerate() {
            for (t, h) in samples(t0, t1, 20000) {
                let x = unit(mirror_on(p, view.axis(t), terrain));
                let th = dot(x, pa.up).clamp(-1., 1.).acos();
                let sc = if th > 1e-12 { R * th / th.sin() } else { R };
                let (e, nn) = (sc * dot(x, pa.eb), sc * dot(x, pa.nb));
                if e.abs() <= 60. && nn.abs() <= 60. {
                    rows.extend([k as f64, t, e, nn, h * h]);
                }
            }
        }
        println!("delta at lon {lo} lat {la}: offset east {:.2} km north {:.2} km from the patch centre; {} track samples inside the patch", {
            let x = unit(p); let th = dot(x, pa.up).clamp(-1., 1.).acos(); R * th / th.sin() * dot(x, pa.eb)
        }, {
            let x = unit(p); let th = dot(x, pa.up).clamp(-1., 1.).acos(); R * th / th.sin() * dot(x, pa.nb)
        }, rows.len() / 5);
        if let Some(out) = v.get(2) {
            let f = hdf5::File::create(out)?;
            f.new_dataset::<f64>().shape((rows.len() / 5, 5)).create("track_look_time_east_north_weight")?.write_raw(&rows)?;
        }
        return Ok(());
    }
    ensure!(a.len() == 5, "need MIRROR_MAP_H5 OUT_H5");
    let mut map = Raster::open(&a[3])?;
    if let Some(km) = map_smooth {
        map.smooth(km);
        println!("mirror-region map smoothed with a Gaussian of {km} km (diffuse part only)");
    }
    let terrain = match std::env::var_os("LOLA_DEM_DIR") {
        Some(d) => Some(Terrain::open(Path::new(&d))?),
        None => None,
    };
    println!("terrain: {}", terrain.as_ref().map_or("sphere".to_string(), |t| format!("LOLA, {} pixels per degree", t.pixels_per_degree())));
    let terrain = terrain.as_ref();
    let ferr: Option<Box<dyn Fn(f64) -> f64 + Sync>> = match &phase {
        Some(path) => {
            let h = hdf5::File::open(path)?;
            let (tu, ph) = (read_vec(&h, "utc_s")?, read_vec(&h, "phase_rad")?);
            let dt = tu[1] - tu[0];
            let resid: Vec<f64> = if phase_smooth > 0. {
                let half = (0.5 * phase_smooth / dt).round() as i64;
                (0..ph.len() as i64)
                    .map(|i| {
                        let (a, b) = ((i - half).max(0) as usize, ((i + half) as usize).min(ph.len() - 1));
                        ph[i as usize] - ph[a..=b].iter().sum::<f64>() / (b - a + 1) as f64
                    })
                    .collect()
            } else {
                ph.clone()
            };
            let f: Vec<f64> = (0..resid.len()).map(|i| {
                let (a, b) = (i.saturating_sub(1), (i + 1).min(resid.len() - 1));
                phase_sign * (resid[b] - resid[a]) / (tu[b] - tu[a]) / std::f64::consts::TAU
            }).collect();
            let rms = (f.iter().map(|v| v * v).sum::<f64>() / f.len() as f64).sqrt();
            println!("residual Doppler error model: rms {:.3} mHz (sign {phase_sign}, smoothing {phase_smooth} s)", 1e3 * rms);
            Some(Box::new(move |t: f64| {
                let x = ((t - tu[0]) / dt).clamp(0., (tu.len() - 1) as f64);
                let i = (x as usize).min(tu.len() - 2);
                let fr = x - i as f64;
                f[i] * (1. - fr) + f[i + 1] * fr
            }))
        }
        None => None,
    };
    let ferr = &ferr;
    // Leakage model per look, parallel over rows.
    let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8);
    let mut leak = vec![0f64; looks * n * n];
    for (k, &(t0, t1)) in pa.times.iter().enumerate() {
        let ts: Vec<(V, f64, V)> = samples(t0, t1, m)
            .into_iter()
            .map(|(t, h)| {
                // Shift (unit-sphere units) of the mirror point for the residual Doppler error.
                let sh = match &ferr {
                    Some(fe) => {
                        let (a, b) = (view.at(t - 1.), view.at(t + 1.));
                        let ud = [0, 1, 2].map(|q| (b[q] - a[q]) / 2.);
                        let g = 2. / LAMBDA * dot(ud, ud).sqrt() * R * 1e3; // Hz per unit-sphere length
                        let f = fe(t + epoch);
                        let un = unit(ud);
                        un.map(|v| -f / g * v)
                    }
                    None => [0.; 3],
                };
                (view.axis(t), h, sh)
            })
            .collect();
        let hs: f64 = ts.iter().map(|x| x.1).sum();
        // Floor on the mirror-point motion per sample: one 125 m cell over the whole look.
        let vmin = 0.125 / m as f64;
        let rows = n.div_ceil(threads);
        let (pa, map, ts, weight) = (&pa, &map, &ts, &weight);
        std::thread::scope(|s| {
            for (c, chunk) in leak[k * n * n..(k + 1) * n * n].chunks_mut(rows * n).enumerate() {
                s.spawn(move || {
                    for (jj, row) in chunk.chunks_mut(n).enumerate() {
                        let j = c * rows + jj;
                        for (i, v) in row.iter_mut().enumerate() {
                            let q0 = pa.point(i, j);
                            let q = match terrain {
                                Some(t) => t.point(q0.map(|v| R * v)),
                                None => q0.map(|v| R * v),
                            };
                            let mut acc = 0.;
                            let mut prev: Option<V> = None;
                            for &(w, h, sh) in ts {
                                let mq0 = mirror_on(q, w, terrain).map(|v| v / R);
                                let mq = [0, 1, 2].map(|k| mq0[k] + sh[k]);
                                // Speed of the mirror point (km per sample step).
                                let step = prev.map_or(f64::NAN, |p| R * dot([0, 1, 2].map(|k| mq[k] - p[k]), [0, 1, 2].map(|k| mq[k] - p[k])).sqrt());
                                prev = Some(mq);
                                if !step.is_finite() {
                                    continue;
                                }
                                let (lo, la) = lonlat(mq);
                                let wt = match weight.as_str() {
                                    "h" => h,
                                    "h2" => h * h,
                                    _ => h * h / step.max(vmin),
                                };
                                acc += wt * map.at(lo, la);
                            }
                            *v = acc / hs;
                        }
                    }
                });
            }
        });
    }
    // Least-squares leakage scale from look-to-look differences.
    let ok: Vec<bool> = (0..n * n).map(|c| (0..looks).all(|k| { let v = pa.p[k * n * n + c]; v.is_finite() && v > 0. })).collect();
    let (mut sxy, mut sxx) = (0., 0.);
    for c in 0..n * n {
        if !ok[c] || (0..looks).any(|k| !leak[k * n * n + c].is_finite()) {
            continue;
        }
        let ym = (0..looks).map(|k| pa.p[k * n * n + c]).sum::<f64>() / looks as f64;
        let lm = (0..looks).map(|k| leak[k * n * n + c]).sum::<f64>() / looks as f64;
        for k in 0..looks {
            let dl = leak[k * n * n + c] - lm;
            sxy += (pa.p[k * n * n + c] - ym) * dl;
            sxx += dl * dl;
        }
    }
    let fitted = if sxx > 0. { sxy / sxx } else { 0. };
    // --scale fixes the leakage gain (e.g. from a point-scatterer simulation) instead of fitting it.
    let scale = fixed_scale.unwrap_or(fitted);
    if fixed_scale.is_some() {
        println!("leakage gain fixed at {scale:.3} (least-squares fit would give {fitted:.3})");
    }
    // Per-look correlation of the observed and modelled deviations from the look mean.
    let corr_k: Vec<f64> = (0..looks)
        .map(|k| {
            let (mut xy, mut xx, mut yy) = (0., 0., 0.);
            for c in 0..n * n {
                if !ok[c] || (0..looks).any(|q| !leak[q * n * n + c].is_finite()) {
                    continue;
                }
                let ym = (0..looks).map(|q| pa.p[q * n * n + c]).sum::<f64>() / looks as f64;
                let lm = (0..looks).map(|q| leak[q * n * n + c]).sum::<f64>() / looks as f64;
                let (dy, dl) = (pa.p[k * n * n + c] - ym, leak[k * n * n + c] - lm);
                xy += dy * dl;
                xx += dl * dl;
                yy += dy * dy;
            }
            xy / (xx * yy).sqrt()
        })
        .collect();
    println!("correlation of observed and modelled look deviations per look: {}", corr_k.iter().map(|v| format!("{v:+.3}")).collect::<Vec<_>>().join(" "));
    let means: Vec<f64> = (0..looks)
        .map(|k| {
            let v: Vec<f64> = (0..n * n).filter(|&c| ok[c]).map(|c| pa.p[k * n * n + c]).collect();
            v.iter().sum::<f64>() / v.len().max(1) as f64
        })
        .collect();
    let mut corr = pa.p.clone();
    for k in 0..looks {
        for c in 0..n * n {
            if ok[c] {
                corr[k * n * n + c] = (pa.p[k * n * n + c] - scale * leak[k * n * n + c]).max(0.01 * means[k]);
            }
        }
    }
    // Look-to-look spread of log power (smoothed over 5 x 5 cells to reduce speckle).
    let spread = |img: &[f64]| -> f64 {
        let b = 5;
        let (mut s, mut cnt) = (0., 0.);
        for jb in 0..n / b {
            for ib in 0..n / b {
                let cells: Vec<usize> = (0..b * b).map(|q| (jb * b + q / b) * n + ib * b + q % b).collect();
                if !cells.iter().all(|&c| ok[c]) {
                    continue;
                }
                let v: Vec<f64> = (0..looks).map(|k| 10. * (cells.iter().map(|&c| img[k * n * n + c]).sum::<f64>() / (b * b) as f64).log10()).collect();
                let mu = v.iter().sum::<f64>() / looks as f64;
                s += v.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / (looks - 1) as f64;
                cnt += 1.;
            }
        }
        (s / cnt).sqrt()
    };
    let (s0, s1) = (spread(&pa.p), spread(&corr));
    println!("leakage scale {scale:.3}; look-to-look spread (5x5 cells) {s0:.3} dB -> {s1:.3} dB");
    let f = hdf5::File::create(&a[4])?;
    f.new_dataset::<f64>().shape((looks, n, n)).create("normalized_look_power")?.write_raw(&corr)?;
    f.new_dataset::<f32>().shape((looks, n, n)).create("leakage_model")?.write_raw(&leak.iter().map(|v| (*v * scale) as f32).collect::<Vec<_>>())?;
    let h = hdf5::File::open(&a[2])?;
    for name in ["east_km", "north_km", "centre_lon_lat_deg", "utc_look_start_end_s", "range_axis_east_north", "doppler_rate_rad_per_km_s", "range_delay_s_per_km", "fold_phase_rms_rad_at_10km"] {
        if let Ok(v) = read_vec(&h, name) {
            save_vec(&f, name, &v)?;
        }
    }
    for name in ["surface_model", "power_pooling"] {
        if let Ok(at) = h.attr(name) {
            text(&f, name, &at.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string())?;
        }
    }
    save_vec(&f, "leakage_scale", &[scale])?;
    save_vec(&f, "look_spread_db_before_after", &[s0, s1])?;
    text(&f, "leakage", "Opposite-hemisphere leakage removed: per look, the Hann-weighted time average of the mirror-region reflectivity at the reflection of each cell across the turning Doppler-equator plane, scaled by a least-squares fit to the look-to-look differences, subtracted from the look power.")?;
    if let Some(prefix) = png {
        let mean_of = |img: &[f64]| -> Vec<f64> { (0..n * n).map(|c| if ok[c] { (0..looks).map(|k| img[k * n * n + c]).sum::<f64>() / looks as f64 } else { f64::NAN }).collect() };
        let model: Vec<f64> = leak.iter().map(|v| v * scale).collect();
        for (tag, img) in [("before", mean_of(&pa.p)), ("model", mean_of(&model)), ("after", mean_of(&corr))] {
            render(&format!("{prefix}-{tag}.png"), &img, &pa.east)?;
        }
    }
    Ok(())
}

fn render(path: &str, img: &[f64], east: &[f64]) -> Result<()> {
    use rustplotlib::*;
    let n = east.len();
    let db: Vec<f64> = img.iter().map(|v| if v.is_finite() && *v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
    let mut fin: Vec<f64> = db.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let shown: Vec<f64> = db.iter().map(|v| if v.is_finite() { v.clamp(lo, hi) - med } else { lo - med }).collect();
    let d = east[1] - east[0];
    let edges: Vec<f64> = (0..=n).map(|i| east[0] - 0.5 * d + i as f64 * d).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 128.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", "North (km)");
    ax.xticks = vec![-50., 0., 50.];
    ax.yticks = vec![-50., 0., 50.];
    let mut panel = Panel::new(Rect::new(18., 6., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, shown, sc)?));
    fig.panels.push(panel);
    let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(18., 112., 94., 2.), sc, "Power relative to median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}
