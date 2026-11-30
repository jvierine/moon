//! Combine patch products into a latitude-longitude map.
//!
//! mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD] [--no-area]
//! Every patch-NNNNN.h5 contributes the mean linear power of its looks, in dB. Unless --no-area,
//! each look is first multiplied by its focused k-space support density, the product of the
//! delay gradient along range (s/km) and the cross-range Doppler rate (rad/km/s) at the patch
//! centre: distributed-target power is proportional to the resolution-cell area, which scales
//! as the inverse of that product (large near the sub-radar point and the Doppler equator).
//! The map is then a backscatter estimate up to one constant. Sampling: each map pixel
//! within the patch disc is mapped to azimuthal-equidistant offsets from the patch centre on the
//! 1737.4 km sphere and samples the patch grid bilinearly. Cells
//! are blended over the whole square patch with weight cos^2(pi x / (2 h)) cos^2(pi y / (2 h))
//! for east/north offsets x, y and half-width h, times 0.2 for patches whose worst height-fold phase error at
//! 10 km exceeds RAD (default 3 rad; near the Doppler equator). The map is simple cylindrical
//! at P pixels per degree (default 60) over longitudes L0..L1 (default -110..110) and all
//! latitudes; it stores the weighted mean dB and the summed weight.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};

const R: f64 = 1737.4;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let ppd = take("--ppd", 1).map(|v| v[0]).unwrap_or(60.);
    let lr = take("--lon-range", 2).unwrap_or(vec![-110., 110.]);
    let fold_limit = take("--fold-limit", 1).map(|v| v[0]).unwrap_or(3.);
    let area = !a.iter().any(|v| v == "--no-area");
    a.retain(|v| v != "--no-area");
    ensure!(a.len() == 3, "usage: mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD] [--no-area]");
    let (nx, ny) = (((lr[1] - lr[0]) * ppd).round() as usize, (180. * ppd).round() as usize);
    let mut sum = vec![0f32; nx * ny];
    let mut wts = vec![0f32; nx * ny];
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "h5") && !p.to_string_lossy().contains(".tmp."))
        .collect();
    files.sort();
    let (mut used, mut flagged) = (0, 0);
    for path in &files {
        let Ok(h) = hdf5::File::open(path) else { continue };
        let Ok(ds) = h.dataset("normalized_look_power") else { continue };
        let s = ds.shape();
        let (looks, n) = (s[0], s[1]);
        let p = ds.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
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
        // All-look mean in dB on the patch grid; NaN where any look lacks support.
        let mean: Vec<f64> = (0..n * n)
            .map(|c| {
                let v: Vec<f64> = (0..looks).map(|k| p[k * n * n + c] * density[k]).filter(|x| x.is_finite() && *x > 0.).collect();
                if v.len() < looks { f64::NAN } else { 10. * (v.iter().sum::<f64>() / looks as f64).log10() }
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
        let iy0 = ((90. - la1) * ppd).floor().max(0.) as usize;
        let iy1 = (((90. - la0) * ppd).ceil() as usize).min(ny);
        for iy in iy0..iy1 {
            let lat = (90. - (iy as f64 + 0.5) / ppd).to_radians();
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
                    let (mut s, mut ws) = (0., 0.);
                    for (dj, wy) in [(0, 1. - ty), (1, ty)] {
                        for (di, wx) in [(0, 1. - tx), (1, tx)] {
                            let v = mean[(j0 + dj) * n + i0 + di];
                            if v.is_finite() {
                                s += wx * wy * v;
                                ws += wx * wy;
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
                    let w = quality * ((hp * x).cos() * (hp * y).cos()).powi(2);
                    let k = iy * nx + ix;
                    sum[k] += (w * s / ws) as f32;
                    wts[k] += w as f32;
                }
            }
        }
        used += 1;
    }
    let map: Vec<f32> = sum.iter().zip(&wts).map(|(s, w)| if *w > 0. { s / w } else { f32::NAN }).collect();
    let f = hdf5::File::create(&a[2])?;
    f.new_dataset::<f32>().shape((ny, nx)).create("power_db")?.write_raw(&map)?;
    f.new_dataset::<f32>().shape((ny, nx)).create("weight")?.write_raw(&wts)?;
    save_vec(&f, "lon_range_deg", &lr)?;
    save_vec(&f, "pixels_per_degree", &[ppd])?;
    text(&f, "layout", "Simple cylindrical: row 0 at 90 N, pixel edges at multiples of 1/ppd degrees; longitude east from lon_range_deg[0].")?;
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
    Ok(())
}
