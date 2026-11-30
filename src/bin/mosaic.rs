//! Combine patch products into a latitude-longitude map.
//!
//! mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD]
//! Every patch-NNNNN.h5 contributes the mean linear power of its looks, in dB, at each cell
//! centre (azimuthal-equidistant offsets from the patch centre on the 1737.4 km sphere). Cells
//! are blended with weight cos^2(pi r / (2 R_p)) for distance r from the patch centre within
//! R_p = half the patch width, times 0.2 for patches whose worst height-fold phase error at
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
    ensure!(a.len() == 3, "usage: mosaic PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1] [--fold-limit RAD]");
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
        let half = 0.5 * (east[n - 1] - east[0]) + 0.5 * (east[1] - east[0]);
        let (lon0, lat0) = (c[0].to_radians(), c[1].to_radians());
        let up = [lat0.cos() * lon0.cos(), lat0.cos() * lon0.sin(), lat0.sin()];
        let eb = [-lon0.sin(), lon0.cos(), 0.];
        let nb = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
        for j in 0..n {
            for i in 0..n {
                let v: Vec<f64> = (0..looks).map(|k| p[(k * n + j) * n + i]).filter(|x| x.is_finite() && *x > 0.).collect();
                if v.len() < looks {
                    continue;
                }
                let db = 10. * (v.iter().sum::<f64>() / looks as f64).log10();
                let (x, y) = (east[i], east[j]);
                let r = x.hypot(y);
                if r >= half {
                    continue;
                }
                let w = quality * (std::f64::consts::FRAC_PI_2 * r / half).cos().powi(2);
                let th = r / R;
                let sc = if r > 0. { th.sin() / r } else { 0. };
                let q: Vec<f64> = (0..3).map(|k| th.cos() * up[k] + sc * (x * eb[k] + y * nb[k])).collect();
                let lon = q[1].atan2(q[0]).to_degrees();
                let lat = q[2].clamp(-1., 1.).asin().to_degrees();
                let ix = ((lon - lr[0]) * ppd).floor();
                let iy = ((90. - lat) * ppd).floor();
                if ix < 0. || iy < 0. || ix as usize >= nx || iy as usize >= ny {
                    continue;
                }
                let k = iy as usize * nx + ix as usize;
                sum[k] += (w * db) as f32;
                wts[k] += w as f32;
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
    text(&f, "content", "Weighted mean over patches of the all-look mean scattering-normalized power (dB, absolute calibration as in the patch products).")?;
    println!("{used} patches used ({flagged} down-weighted near the Doppler equator); map {nx} x {ny}");
    Ok(())
}
