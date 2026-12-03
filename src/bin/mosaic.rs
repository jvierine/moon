//! Combine patch products into a latitude-longitude map.
//!
//! mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD] [--no-area]
//!        [--geometry SECTOR_STATES_H5] [--density-floor F] [--min-sep KM] [--combine mean|median]
//!        [--min-looks N] [--lat-range B0 B1] [--leak-km L] [--png OUT_PNG]
//! Every patch-NNNNN.h5 contributes the mean linear power of its looks, in dB. Unless --no-area,
//! each look is first multiplied by its focused k-space support density, the product of the
//! delay gradient along range (s/km) and the cross-range Doppler rate (rad/km/s) at the patch
//! centre: distributed-target power is proportional to the resolution-cell area, which scales
//! as the inverse of that product (large near the sub-radar point and the Doppler equator).
//! The map is then a backscatter estimate up to one constant. With --geometry the density varies
//! per patch cell as |n . (u x du/dt)| (n the sphere normal, u the Moon-fixed unit line of sight
//! interpolated from the 10-minute mid-block frames at the look's mid-time), times one global
//! calibration: the median ratio of the stored centre densities to that expression. Densities are floored at F (default 0.1) times the median centre density, so
//! cells on the Doppler equator, where the first-order density vanishes, are not blown up.
//! Sampling: each map pixel
//! within the patch disc is mapped to azimuthal-equidistant offsets from the patch centre on the
//! 1737.4 km sphere and samples the patch grid bilinearly. Cells
//! are blended over the whole square patch with weight cos^2(pi x / (2 h)) cos^2(pi y / (2 h))
//! for east/north offsets x, y and half-width h, times 0.2 for patches whose worst height-fold phase error at
//! 10 km exceeds RAD (default 3 rad; near the Doppler equator). The map is simple cylindrical
//! at P pixels per degree (default 60) over longitudes L0..L1 (default -110..110) and all
//! latitudes; it stores the weighted mean dB and the summed weight.
//!
//! Ambiguity handling (needs --geometry): a point q and its mirror across a look's Doppler
//! equator, the plane q . w = 0 with w = u x du/dt, have the same delay and Doppler in that look;
//! energy from the other hemisphere is only separated by the slow change of w during the look.
//! --min-sep KM drops a look at a cell closer than KM (R |q . w/|w||) to that look's Doppler
//! equator. --combine median takes the per-cell median over the remaining looks instead of the
//! mean: leakage from the opposite hemisphere only adds power and moves between looks as the
//! libration turns the geometry, so the median rejects it where fewer than half the looks are
//! contaminated (it is biased low by a constant factor for speckle, the same everywhere).
//! Cells with fewer than --min-looks usable looks (default 1, or 3 with --min-sep) are empty;
//! a patch's blend weight is multiplied by its fraction of usable looks at the cell.
//! --leak-km L (needs --geometry) weights each remaining look at a cell by d^2 / (d^2 + L^2), d the
//! cell's distance from that look's Doppler equator, so looks with more expected leakage from the
//! other hemisphere count less; the looks are then combined as a weighted mean of linear power.
//! --lat-range limits the map to latitudes B0..B1 (default all) and only reads patches whose centre
//! lies within 2.5 degrees of the region. The output also holds patch_spread_db, the weighted
//! standard deviation across overlapping patches (NaN where one patch covers the pixel), as a
//! seam check. --png renders the region (grayscale, 1st..99th percentile).
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;
const EPOCH: &str = "2026-11-27T16:51:58.952250Z";

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Apparent rotation vector u x du/dt (rad/s) at UTC t from mid-block Moon-fixed view vectors.
fn apparent_rotation(units: &[[f64; 3]], epoch: f64, t: f64) -> [f64; 3] {
    let x = ((t - epoch) / 600. - 0.5).clamp(0., (units.len() - 1) as f64 - 1e-9);
    let b = x as usize;
    let f = x - b as f64;
    let mut u = [0.; 3];
    for k in 0..3 {
        u[k] = units[b][k] * (1. - f) + units[b + 1][k] * f;
    }
    let du = [0, 1, 2].map(|k| (units[b + 1][k] - units[b][k]) / 600.);
    cross(u, du)
}

/// Grayscale rendering of the region in longitude and latitude (1st..99th percentile, black low).
fn render(out: &str, map: &[f32], nx: usize, ny: usize, lon0: f64, top: f64, ppd: f64) -> Result<()> {
    use rustplotlib::*;
    let mut fin: Vec<f64> = map.iter().filter(|v| v.is_finite()).map(|v| *v as f64).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let (lo, hi, med) = (fin[fin.len() / 100], fin[fin.len() * 99 / 100], fin[fin.len() / 2]);
    let xe: Vec<f64> = (0..=nx).map(|i| lon0 + i as f64 / ppd).collect();
    let ye: Vec<f64> = (0..=ny).map(|j| top - ny as f64 / ppd + j as f64 / ppd).collect();
    // Field rows run from the bottom (south) up.
    let data: Vec<f64> = (0..ny).rev().flat_map(|j| map[j * nx..(j + 1) * nx].to_vec()).map(|v| if v.is_finite() { (v as f64).clamp(lo, hi) - med } else { lo - med }).collect();
    let aspect = (ny as f64 / nx as f64) / ((top - 0.5 * ny as f64 / ppd).to_radians().cos().max(0.05));
    let w = 150.;
    let h = (w * aspect).min(180.);
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 9. });
    fig.width_mm = 170.;
    fig.height_mm = h + 30.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo - med, hi - med], Normalization::Linear, lunar_sar::power_colormap())?);
    let ax = Axes::new([xe[0], xe[nx]], [ye[0], ye[ny]], "Longitude (deg)", "Latitude (deg)");
    let mut panel = Panel::new(Rect::new(14., 4., w, h), ax);
    panel.push(Layer::Pcolormesh(Field::new(xe, ye, data, sc)?));
    fig.panels.push(panel);
    let st = [1., 2., 4., 5.].into_iter().find(|s| (hi - lo) / s <= 6.).unwrap_or(10.);
    let ticks: Vec<f64> = (((lo - med) / st).ceil() as i32..=((hi - med) / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(14., h + 14., w, 2.), sc, "Power relative to the region median (dB)".to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(out)?;
    Ok(())
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let ppd = take("--ppd", 1).map(|v| v[0]).unwrap_or(60.);
    let lr = take("--lon-range", 2).unwrap_or(vec![-110., 110.]);
    let fold_limit = take("--fold-limit", 1).map(|v| v[0]).unwrap_or(3.);
    let floor = take("--density-floor", 1).map(|v| v[0]).unwrap_or(0.1);
    let min_sep = take("--min-sep", 1).map(|v| v[0]);
    let leak_km = take("--leak-km", 1).map(|v| v[0]);
    let br = take("--lat-range", 2).unwrap_or(vec![-90., 90.]);
    let min_looks = take("--min-looks", 1).map(|v| v[0] as usize).unwrap_or(if min_sep.is_some() { 3 } else { 1 });
    let median = match a.iter().position(|v| v == "--combine") {
        Some(i) => {
            let m = a.drain(i..i + 2).nth(1).unwrap();
            ensure!(m == "mean" || m == "median", "--combine mean|median");
            m == "median"
        }
        None => false,
    };
    let png = a.iter().position(|v| v == "--png").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let area = !a.iter().any(|v| v == "--no-area");
    a.retain(|v| v != "--no-area");
    let geometry = a.iter().position(|v| v == "--geometry").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    let units: Vec<[f64; 3]> = match &geometry {
        Some(g) => read_vec(&hdf5::File::open(g)?, "mid_frames")?
            .chunks_exact(36)
            .map(|v| {
                let u = Frame { data: v.try_into().unwrap() }.view();
                let n = dot(u, u).sqrt();
                u.map(|x| x / n)
            })
            .collect(),
        None => Vec::new(),
    };
    ensure!(a.len() == 3, "usage: mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD] [--no-area] [--geometry G] [--min-sep KM] [--combine mean|median]");
    ensure!(min_sep.is_none() || !units.is_empty(), "--min-sep needs --geometry");
    ensure!(leak_km.is_none() || !units.is_empty(), "--leak-km needs --geometry");
    ensure!(br[0] < br[1] && br[0] >= -90. && br[1] <= 90., "--lat-range B0 B1 within -90..90");
    let (nx, ny) = (((lr[1] - lr[0]) * ppd).round() as usize, ((br[1] - br[0]) * ppd).round() as usize);
    let top = br[1];
    let mut sum = vec![0f32; nx * ny];
    let mut wts = vec![0f32; nx * ny];
    let mut sum2 = vec![0f32; nx * ny];
    let mut npatch = vec![0u16; nx * ny];
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "h5") && !p.to_string_lossy().contains(".tmp."))
        .collect();
    files.sort();
    // Median stored centre density over all patches and looks (for the floor) and, with
    // geometry, the median ratio of stored density to |n . (u x du/dt)| at the centre (the
    // calibration of the per-cell density).
    let (floor_value, calibration) = if area {
        let (mut all, mut ratio): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
        for path in &files {
            let Ok(h) = hdf5::File::open(path) else { continue };
            let (Ok(g), Ok(d)) = (read_vec(&h, "range_delay_s_per_km"), read_vec(&h, "doppler_rate_rad_per_km_s")) else { continue };
            let dens: Vec<f64> = g.iter().zip(&d).map(|(g, d)| 1e9 * (g * d).abs()).collect();
            if !units.is_empty() {
                let (Ok(c), Ok(utc)) = (read_vec(&h, "centre_lon_lat_deg"), read_vec(&h, "utc_look_start_end_s")) else { continue };
                let (lo, la) = (c[0].to_radians(), c[1].to_radians());
                let up = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
                for (w, v) in utc.chunks_exact(2).zip(&dens) {
                    let x = dot(up, apparent_rotation(&units, epoch, 0.5 * (w[0] + w[1]))).abs();
                    if x > 0. {
                        ratio.push(v / x);
                    }
                }
            }
            all.extend(dens);
        }
        all.sort_by(f64::total_cmp);
        let med = all.get(all.len() / 2).copied().unwrap_or(0.);
        // The median is robust to imprecise ratios where the centre density is near zero.
        let mut strong = ratio;
        strong.sort_by(f64::total_cmp);
        let cal = if strong.is_empty() { 0. } else { strong[strong.len() / 2] };
        if cal > 0. {
            let q = |f: f64| strong[((strong.len() - 1) as f64 * f) as usize];
            println!("density calibration: median ratio {:.4e}, 5/95 percent {:.4e} {:.4e}", cal, q(0.05), q(0.95));
        }
        (floor * med, cal)
    } else {
        (0., 0.)
    };
    let (mut used, mut flagged) = (0, 0);
    for path in &files {
        let Ok(h) = hdf5::File::open(path) else { continue };
        let Ok(ds) = h.dataset("normalized_look_power") else { continue };
        let s = ds.shape();
        let (looks, n) = (s[0], s[1]);
        let p = ds.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let clon = (c[0] + 180.).rem_euclid(360.) - 180.;
        if c[1] < br[0] - 2.5 || c[1] > br[1] + 2.5 || clon < lr[0] - 2.5 / c[1].to_radians().cos().max(0.05) || clon > lr[1] + 2.5 / c[1].to_radians().cos().max(0.05) {
            continue;
        }
        let fold = read_vec(&h, "fold_phase_rms_rad_at_10km")?.into_iter().fold(0., f64::max);
        let quality = if fold > fold_limit { flagged += 1; 0.2 } else { 1. };
        let density: Vec<f64> = if area {
            let g = read_vec(&h, "range_delay_s_per_km")?;
            let d = read_vec(&h, "doppler_rate_rad_per_km_s")?;
            // Scaled by 1e9 to keep the numbers near unity (only a constant in dB).
            g.iter().zip(&d).map(|(g, d)| 1e9 * (g * d).abs()).collect()
        } else {
            vec![1.; looks]
        };
        let half = 0.5 * (east[n - 1] - east[0]) + 0.5 * (east[1] - east[0]);
        let (lon0, lat0) = (c[0].to_radians(), c[1].to_radians());
        let up = [lat0.cos() * lon0.cos(), lat0.cos() * lon0.sin(), lat0.sin()];
        let eb = [-lon0.sin(), lon0.cos(), 0.];
        let nb = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
        // Per-look apparent rotation, for per-cell density relative to the centre.
        let rot: Vec<[f64; 3]> = if !units.is_empty() {
            read_vec(&h, "utc_look_start_end_s")?.chunks_exact(2).map(|w| apparent_rotation(&units, epoch, 0.5 * (w[0] + w[1]))).collect()
        } else {
            Vec::new()
        };
        let cell_density = |k: usize, c: usize| -> f64 {
            if !area {
                return 1.;
            }
            let mut d = density[k];
            if let (Some(w), true) = (rot.get(k), area && calibration > 0.) {
                let (x, y) = (east[c % n], east[c / n]);
                let r = x.hypot(y);
                let th = r / R;
                let sc = if r > 0. { th.sin() / r } else { 0. };
                let q: [f64; 3] = [0, 1, 2].map(|i| th.cos() * up[i] + sc * (x * eb[i] + y * nb[i]));
                d = calibration * dot(q, *w).abs();
            }
            d.max(floor_value)
        };
        // Distance (km) of a patch cell from look k's Doppler equator.
        let sep = |k: usize, c: usize| -> f64 {
            let w = rot[k];
            let wn = dot(w, w).sqrt();
            let (x, y) = (east[c % n], east[c / n]);
            let r = x.hypot(y);
            let th = r / R;
            let sc = if r > 0. { th.sin() / r } else { 0. };
            let q: [f64; 3] = [0, 1, 2].map(|i| th.cos() * up[i] + sc * (x * eb[i] + y * nb[i]));
            R * dot(q, w).abs() / wn
        };
        // Per-cell combination in dB on the patch grid, and the fraction of usable looks. Without
        // --min-sep a cell needs every look (as before); with it, at least min_looks.
        let combined: Vec<(f64, f64)> = (0..n * n)
            .map(|c| {
                let kept: Vec<(f64, f64)> = (0..looks)
                    .filter(|&k| min_sep.is_none_or(|d| sep(k, c) >= d))
                    .map(|k| {
                        let w = leak_km.map_or(1., |l| {
                            let d = sep(k, c);
                            d * d / (d * d + l * l)
                        });
                        (p[k * n * n + c] * cell_density(k, c), w)
                    })
                    .filter(|(x, _)| x.is_finite() && *x > 0.)
                    .collect();
                let mut v: Vec<f64> = kept.iter().map(|x| x.0).collect();
                let need = if min_sep.is_some() { min_looks } else { looks.max(min_looks) };
                if v.len() < need || v.is_empty() {
                    return (f64::NAN, 0.);
                }
                let val = if median {
                    v.sort_by(f64::total_cmp);
                    let m = v.len();
                    if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
                } else if leak_km.is_some() {
                    let ws: f64 = kept.iter().map(|x| x.1).sum();
                    if ws <= 0. {
                        return (f64::NAN, 0.);
                    }
                    kept.iter().map(|x| x.0 * x.1).sum::<f64>() / ws
                } else {
                    v.iter().sum::<f64>() / v.len() as f64
                };
                (10. * val.log10(), v.len() as f64 / looks as f64)
            })
            .collect();
        let dx = east[1] - east[0];
        // Pull: every map pixel within the patch disc samples the grid bilinearly, so no
        // pixel is skipped where map pixels are finer than patch cells (high latitudes).
        let dlat = (std::f64::consts::SQRT_2 * half / R).to_degrees();
        let (la0, la1) = ((c[1] - dlat).max(-90.), (c[1] + dlat).min(90.));
        let (lo0, lo1) = if la0 <= -89.5 || la1 >= 89.5 {
            (lr[0], lr[1])
        } else {
            let dlon = dlat / la0.to_radians().cos().min(la1.to_radians().cos()).max(1e-3);
            (c[0] - dlon, c[0] + dlon)
        };
        if la1 < br[0] || la0 > br[1] {
            continue;
        }
        let iy0 = ((top - la1) * ppd).floor().max(0.) as usize;
        let iy1 = (((top - la0) * ppd).ceil().max(0.) as usize).min(ny);
        for iy in iy0..iy1 {
            let lat = (top - (iy as f64 + 0.5) / ppd).to_radians();
            for lon_shift in [-360., 0., 360.] {
                let (a0, a1) = (lo0 + lon_shift, lo1 + lon_shift);
                let ix0 = ((a0.max(lr[0]) - lr[0]) * ppd).floor().max(0.) as usize;
                let ix1 = (((a1.min(lr[1]) - lr[0]) * ppd).ceil().max(0.) as usize).min(nx);
                for ix in ix0..ix1 {
                    let lon = (lr[0] + (ix as f64 + 0.5) / ppd).to_radians();
                    let q = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
                    let cth = (0..3).map(|k| q[k] * up[k]).sum::<f64>().clamp(-1., 1.);
                    let th = cth.acos();
                    let r = R * th;
                    if cth <= 0. {
                        continue;
                    }
                    let sc = if th > 1e-12 { r / th.sin() } else { R };
                    let x = sc * (0..3).map(|k| q[k] * eb[k]).sum::<f64>();
                    let y = sc * (0..3).map(|k| q[k] * nb[k]).sum::<f64>();
                    let (fx, fy) = ((x - east[0]) / dx, (y - east[0]) / dx);
                    if fx < 0. || fy < 0. || fx >= (n - 1) as f64 || fy >= (n - 1) as f64 {
                        continue;
                    }
                    let (i0, j0) = (fx as usize, fy as usize);
                    let (tx, ty) = (fx - i0 as f64, fy - j0 as f64);
                    let (mut s, mut ws, mut fr) = (0., 0., 0.);
                    for (dj, wy) in [(0, 1. - ty), (1, ty)] {
                        for (di, wx) in [(0, 1. - tx), (1, tx)] {
                            let (v, f) = combined[(j0 + dj) * n + i0 + di];
                            if v.is_finite() {
                                s += wx * wy * v;
                                ws += wx * wy;
                                fr += wx * wy * f;
                            }
                        }
                    }
                    if ws < 0.5 {
                        continue;
                    }
                    if x.abs() >= half || y.abs() >= half {
                        continue;
                    }
                    let hp = std::f64::consts::FRAC_PI_2 / half;
                    let w = quality * (fr / ws) * ((hp * x).cos() * (hp * y).cos()).powi(2);
                    let k = iy * nx + ix;
                    sum[k] += (w * s / ws) as f32;
                    sum2[k] += (w * (s / ws) * (s / ws)) as f32;
                    wts[k] += w as f32;
                    npatch[k] += 1;
                }
            }
        }
        used += 1;
    }
    let map: Vec<f32> = sum.iter().zip(&wts).map(|(s, w)| if *w > 0. { s / w } else { f32::NAN }).collect();
    let spread: Vec<f32> = (0..nx * ny)
        .map(|k| if npatch[k] >= 2 && wts[k] > 0. { (sum2[k] / wts[k] - map[k] * map[k]).max(0.).sqrt() } else { f32::NAN })
        .collect();
    let mut sp: Vec<f32> = spread.iter().copied().filter(|v| v.is_finite()).collect();
    sp.sort_by(f32::total_cmp);
    if !sp.is_empty() {
        println!("patch overlap spread: median {:.2} dB, 90th percentile {:.2} dB over {} pixels", sp[sp.len() / 2], sp[sp.len() * 9 / 10], sp.len());
    }
    let f = hdf5::File::create(&a[2])?;
    f.new_dataset::<f32>().shape((ny, nx)).create("power_db")?.write_raw(&map)?;
    f.new_dataset::<f32>().shape((ny, nx)).create("weight")?.write_raw(&wts)?;
    f.new_dataset::<f32>().shape((ny, nx)).create("patch_spread_db")?.write_raw(&spread)?;
    save_vec(&f, "lon_range_deg", &lr)?;
    save_vec(&f, "lat_range_deg", &br)?;
    save_vec(&f, "pixels_per_degree", &[ppd])?;
    text(&f, "layout", "Simple cylindrical: row 0 at lat_range_deg[1], pixel edges at multiples of 1/ppd degrees from there; longitude east from lon_range_deg[0].")?;
    text(
        &f,
        "content",
        if area {
            "Weighted mean over patches of the all-look mean scattering-normalized power times the focused k-space density (delay gradient x cross-range Doppler rate, 1e9 rad/km^2), in dB: proportional to backscatter per unit area."
        } else {
            "Weighted mean over patches of the all-look mean scattering-normalized power (dB, absolute calibration as in the patch products)."
        },
    )?;
    println!("{used} patches used ({flagged} down-weighted near the Doppler equator); map {nx} x {ny}");
    if let Some(out) = png {
        render(&out, &map, nx, ny, lr[0], top, ppd)?;
    }
    Ok(())
}
