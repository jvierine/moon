//! Coarse per-look maps of the whole near side from the 125 m patches, for the global leakage
//! inversion.
//!
//! look-maps PATCH_DIR OUT_H5 [--ppd 8] [--lon-range -100 100]
//! Every patch-NNNNN.h5 cell of every look is pushed into a simple-cylindrical grid (P pixels per
//! degree, all latitudes) as a linear-power weighted mean, with the mosaic's patch taper
//! cos^2(pi x / 2h) cos^2(pi y / 2h). Cell centres are placed by azimuthal-equidistant offsets from
//! the patch centre on the 1737.4 km sphere. Writes look_power (looks x ny x nx, linear, NaN
//! where empty), weight (looks x ny x nx), lon_range_deg, lat_range_deg, pixels_per_degree and
//! utc_look_start_end_s of the first patch.
//! --healpix NSIDE bins into equal-area HEALPix RING pixels (looks x 1 x 12 NSIDE^2) instead.
//! --geometry SECTOR_STATES_H5 --min-sep KM leaves out a look's cells closer than KM to that look's
//! Doppler equator (at the look mid-time), where the delay-Doppler map folds and each image cell
//! collects power from a strip of surface that widens as 1 / |q . w|. With --geometry every look
//! cell is also multiplied by the area density 1e6 |q . (u x du/dt)| (s^-1), so the maps are
//! backscatter up to one constant: the power of a distributed target is proportional to the
//! resolution-cell area, and that area is the same at a point and its mirror.
use anyhow::{ensure, Result};
use lunar_sar::*;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::{cross, dot, View, EPOCH, R};

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let ppd = take("--ppd", 1).map(|v| v[0]).unwrap_or(8.);
    let lr = take("--lon-range", 2).unwrap_or(vec![-100., 100.]);
    let min_sep = take("--min-sep", 1).map(|v| v[0]);
    // --healpix NSIDE: equal-area HEALPix RING pixels instead of the cylindrical grid.
    let nside = take("--healpix", 1).map(|v| v[0] as u64);
    let geometry = a.iter().position(|v| v == "--geometry").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    ensure!(min_sep.is_none() || geometry.is_some(), "--min-sep needs --geometry");
    let view = geometry.as_deref().map(View::open).transpose()?;
    let epoch = chrono::DateTime::parse_from_rfc3339(EPOCH)?.timestamp_micros() as f64 * 1e-6;
    ensure!(a.len() == 3, "usage: look-maps PATCH_DIR OUT_H5 [--ppd P] [--lon-range L0 L1]");
    let (nx, ny) = match nside {
        Some(ns) => (lunar_sar::healpix::npix(ns) as usize, 1),
        None => (((lr[1] - lr[0]) * ppd).round() as usize, (180. * ppd).round() as usize),
    };
    let mut files: Vec<_> = std::fs::read_dir(&a[1])?.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.file_name().is_some_and(|n| n.to_string_lossy().starts_with("patch-") && n.to_string_lossy().ends_with(".h5"))).collect();
    files.sort();
    let mut looks = 0;
    let mut sum: Vec<f64> = Vec::new();
    let mut wts: Vec<f64> = Vec::new();
    let mut times: Vec<f64> = Vec::new();
    for (q, path) in files.iter().enumerate() {
        let h = match hdf5::File::open(path) {
            Ok(h) => h,
            Err(_) => continue,
        };
        let ds = h.dataset("normalized_look_power")?;
        let (lk, n) = (ds.shape()[0], ds.shape()[1]);
        // Per look: apparent rotation u x du/dt (per second) at the look mid-time.
        let axes: Vec<[f64; 3]> = match &view {
            Some(v) => read_vec(&h, "utc_look_start_end_s")?
                .chunks_exact(2)
                .map(|w| {
                    let t = 0.5 * (w[0] + w[1]) - epoch;
                    let (a, b, u) = (v.at(t - 1.), v.at(t + 1.), v.at(t));
                    cross(u, [0, 1, 2].map(|k| (b[k] - a[k]) / 2.))
                })
                .collect(),
            None => Vec::new(),
        };
        if looks == 0 {
            looks = lk;
            sum = vec![0.; looks * nx * ny];
            wts = vec![0.; looks * nx * ny];
            times = read_vec(&h, "utc_look_start_end_s")?;
        }
        ensure!(lk == looks, "look count differs in {path:?}");
        let p = ds.read_raw::<f64>()?;
        let east = read_vec(&h, "east_km")?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let (lo, la) = (c[0].to_radians(), c[1].to_radians());
        let up = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
        let eb = [-lo.sin(), lo.cos(), 0.];
        let nb = [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()];
        let half = -east[0] + 0.5 * (east[1] - east[0]);
        let hp = std::f64::consts::FRAC_PI_2 / half;
        for j in 0..n {
            for i in 0..n {
                let (x, y) = (east[i], east[j]);
                let r = x.hypot(y);
                let th = r / R;
                let sc = if r > 0. { th.sin() / r } else { 0. };
                let u: [f64; 3] = [0, 1, 2].map(|k| th.cos() * up[k] + sc * (x * eb[k] + y * nb[k]));
                let g = match nside {
                    Some(ns) => lunar_sar::healpix::vec2pix(ns, u) as usize,
                    None => {
                        let lon = u[1].atan2(u[0]).to_degrees();
                        let lat = u[2].clamp(-1., 1.).asin().to_degrees();
                        let ix = ((lon - lr[0]).rem_euclid(360.) * ppd).floor();
                        let iy = ((90. - lat) * ppd).floor();
                        if ix < 0. || ix >= nx as f64 || iy < 0. || iy >= ny as f64 {
                            continue;
                        }
                        iy as usize * nx + ix as usize
                    }
                };
                let w = ((hp * x).cos() * (hp * y).cos()).powi(2);
                for k in 0..looks {
                    // Area density: power of a distributed target is proportional to the
                    // resolution-cell area, which scales as 1 / |q . (u x du/dt)| (the mosaic's
                    // correction; one global constant). Applied with --geometry.
                    let mut dens = 1.;
                    if let Some(w) = axes.get(k) {
                        let qw = dot(u, *w).abs();
                        if min_sep.is_some_and(|d| R * qw / dot(*w, *w).sqrt() < d) {
                            continue;
                        }
                        dens = 1e6 * qw;
                    }
                    let v = dens * p[k * n * n + j * n + i];
                    if v.is_finite() && v > 0. {
                        sum[k * nx * ny + g] += w * v;
                        wts[k * nx * ny + g] += w;
                    }
                }
            }
        }
        if q % 100 == 0 {
            eprintln!("{} / {} patches", q + 1, files.len());
        }
    }
    let map: Vec<f32> = sum.iter().zip(&wts).map(|(s, w)| if *w > 0. { (s / w) as f32 } else { f32::NAN }).collect();
    let f = hdf5::File::create(&a[2])?;
    f.new_dataset::<f32>().shape((looks, ny, nx)).create("look_power")?.write_raw(&map)?;
    f.new_dataset::<f32>().shape((looks, ny, nx)).create("weight")?.write_raw(&wts.iter().map(|v| *v as f32).collect::<Vec<_>>())?;
    save_vec(&f, "lon_range_deg", &lr)?;
    save_vec(&f, "lat_range_deg", &[-90., 90.])?;
    save_vec(&f, "pixels_per_degree", &[ppd])?;
    save_vec(&f, "utc_look_start_end_s", &times)?;
    text(&f, "method", "Per-look linear-power weighted mean of all 125 m patch cells in each grid cell (patch taper cos^2 cos^2), normalized_look_power units, times the area density 1e6 |q . (u x du/dt)| per look when a geometry is given.")?;
    save_vec(&f, "min_sep_km", &[min_sep.unwrap_or(0.)])?;
    if let Some(ns) = nside {
        save_vec(&f, "healpix_nside", &[ns as f64])?;
        text(&f, "grid", "HEALPix RING scheme (Gorski et al. 2005), Moon-fixed; look_power is looks x 1 x npix")?;
    }
    println!("{} patches, {looks} looks, grid {nx} x {ny} at {ppd} per degree", files.len());
    Ok(())
}
