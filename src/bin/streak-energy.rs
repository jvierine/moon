//! Energy of a leakage streak along a predicted track, and of a compact feature in a mosaic.
//!
//! streak-energy track PATCH_H5 TRACK_H5
//!   Per look: along every 10th track sample inside the patch, the cross-track profile of the look's
//!   excess over the mean of the other looks (+-1.5 km, 125 m steps, bilinear) is integrated over
//!   +-0.75 km after removing the mean of 0.75..1.5 km on both sides, and summed along the track,
//!   in power x cells (cell = the patch cell).
//! streak-energy blob MOSAIC_H5 LON LAT CELL_KM
//!   Excess linear power within 1 km of (lon, lat) over the mean in the 1.5..3 km ring, summed in
//!   power x cells of CELL_KM (mosaic pixel area / cell area).
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

fn bil(img: &[f64], n: usize, x: f64, y: f64) -> f64 {
    if x < 0. || y < 0. || x >= (n - 1) as f64 || y >= (n - 1) as f64 {
        return f64::NAN;
    }
    let (i, j) = (x as usize, y as usize);
    let (tx, ty) = (x - i as f64, y - j as f64);
    img[j * n + i] * (1. - tx) * (1. - ty) + img[j * n + i + 1] * tx * (1. - ty) + img[(j + 1) * n + i] * (1. - tx) * ty + img[(j + 1) * n + i + 1] * tx * ty
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: streak-energy track PATCH TRACK | blob MOSAIC LON LAT CELL_KM");
    if a[1] == "blob" {
        let h = hdf5::File::open(&a[2])?;
        let ds = h.dataset("power_db")?;
        let (ny, nx) = (ds.shape()[0], ds.shape()[1]);
        let db = ds.read_raw::<f32>()?;
        let lr = read_vec(&h, "lon_range_deg")?;
        let br = read_vec(&h, "lat_range_deg")?;
        let ppd = read_vec(&h, "pixels_per_degree")?[0];
        let (lo, la, cell): (f64, f64, f64) = (a[3].parse()?, a[4].parse()?, a[5].parse()?);
        let km_lat = 1737.4 * std::f64::consts::PI / 180.;
        let km_lon = km_lat * la.to_radians().cos();
        let (mut inner, mut ni, mut ring, mut nr) = (0., 0., 0., 0.);
        for j in 0..ny {
            for i in 0..nx {
                let (plo, pla) = (lr[0] + (i as f64 + 0.5) / ppd, br[1] - (j as f64 + 0.5) / ppd);
                let d = ((plo - lo) * km_lon).hypot((pla - la) * km_lat);
                let v = db[j * nx + i];
                if !v.is_finite() || d > 3. {
                    continue;
                }
                let p = 10f64.powf(v as f64 / 10.);
                if d <= 1. {
                    inner += p;
                    ni += 1.;
                } else if d >= 1.5 {
                    ring += p;
                    nr += 1.;
                }
            }
        }
        let pix_area = (km_lat / ppd) * (km_lon / ppd);
        let excess = (inner - ni * ring / nr) * pix_area / (cell * cell);
        println!("blob at {lo} {la}: excess {excess:.4e} power x cells ({ni} pixels inside, ring mean {:.4e}, peak-region mean {:.4e})", ring / nr, inner / ni);
        return Ok(());
    }
    let h = hdf5::File::open(&a[2])?;
    let ds = h.dataset("normalized_look_power")?;
    let (looks, n) = (ds.shape()[0], ds.shape()[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let d = east[1] - east[0];
    let tr = hdf5::File::open(&a[3])?.dataset("track_look_time_east_north_weight")?.read_raw::<f64>()?;
    let rows: Vec<&[f64]> = tr.chunks_exact(5).collect();
    for k in 0..looks {
        let ex: Vec<f64> = (0..n * n)
            .map(|c| {
                let o = (0..looks).filter(|&q| q != k).map(|q| p[q * n * n + c]).sum::<f64>() / (looks - 1) as f64;
                p[k * n * n + c] - o
            })
            .collect();
        let tk: Vec<&&[f64]> = rows.iter().filter(|r| r[0] as usize == k).collect();
        let (mut e, mut used) = (0., 0usize);
        let step = 10;
        for q in (1..tk.len().saturating_sub(1)).step_by(step) {
            let (x, y) = (tk[q][2], tk[q][3]);
            let (dx, dy) = (tk[q + 1][2] - tk[q - 1][2], tk[q + 1][3] - tk[q - 1][3]);
            let l = dx.hypot(dy);
            if l <= 0. {
                continue;
            }
            let (nx, ny) = (-dy / l, dx / l);
            // Along-track length represented by this sample, in cells.
            let (x2, y2) = (tk[(q + step).min(tk.len() - 1)][2], tk[(q + step).min(tk.len() - 1)][3]);
            let seg = (x2 - x).hypot(y2 - y) / d;
            let prof: Vec<(f64, f64)> = (-12..=12).map(|s| {
                let o = s as f64 * 0.125;
                (o, bil(&ex, n, (x + o * nx - east[0]) / d, (y + o * ny - east[0]) / d))
            }).collect();
            if prof.iter().any(|v| !v.1.is_finite()) {
                continue;
            }
            let bg: Vec<f64> = prof.iter().filter(|v| v.0.abs() > 0.75).map(|v| v.1).collect();
            let b = bg.iter().sum::<f64>() / bg.len() as f64;
            let core: f64 = prof.iter().filter(|v| v.0.abs() <= 0.75).map(|v| v.1 - b).sum::<f64>() * 0.125 / d;
            e += core * seg;
            used += 1;
        }
        println!("look {}: streak excess energy {e:.4e} power x cells over {used} track samples", k + 1);
    }
    Ok(())
}
