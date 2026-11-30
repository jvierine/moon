//! Write patch centres for batch imaging.
//!
//! make-centres ROOT OUT_H5 --site LON LAT [--site ...]
//! make-centres ROOT OUT_H5 --tile SPACING_KM [--min-mu MU] [--first N] [--count M]
//! --tile covers the sphere with rows of constant latitude spaced SPACING_KM and centres spaced
//! SPACING_KM along each row, keeping those whose incidence cosine at the mid-observation view
//! is at least MU (default 0.1) in every 10-minute block. --first/--count select a slice of the
//! resulting list, so batches can be split across jobs. Output: lon_deg, lat_deg, index, and
//! the minimum incidence cosine over the observation.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: make-centres ROOT OUT_H5 (--site LON LAT ... | --tile SPACING_KM [--min-mu MU] [--first N] [--count M])");
    let g = hdf5::File::open(Path::new(&a[1]).join("sector-states.h5"))?;
    let mids: Vec<Frame> = read_vec(&g, "mid_frames")?.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect();
    let min_mu = |lon: f64, lat: f64| {
        let (lo, la) = (lon.to_radians(), lat.to_radians());
        let x = [R * la.cos() * lo.cos(), R * la.cos() * lo.sin(), R * la.sin()];
        mids.iter().map(|f| f.incidence_cos(x)).fold(f64::MAX, f64::min)
    };
    let mut list: Vec<(f64, f64)> = Vec::new();
    let mut i = 3;
    let (mut tile, mut mu_min, mut first, mut count) = (None, 0.1, 0usize, usize::MAX);
    while i < a.len() {
        match a[i].as_str() {
            "--site" => {
                list.push((a[i + 1].parse()?, a[i + 2].parse()?));
                i += 3;
            }
            "--tile" => {
                tile = Some(a[i + 1].parse::<f64>()?);
                i += 2;
            }
            "--min-mu" => {
                mu_min = a[i + 1].parse()?;
                i += 2;
            }
            "--first" => {
                first = a[i + 1].parse()?;
                i += 2;
            }
            "--count" => {
                count = a[i + 1].parse()?;
                i += 2;
            }
            v => anyhow::bail!("unrecognised argument {v}"),
        }
    }
    if let Some(s) = tile {
        let dlat = (s / R).to_degrees();
        let rows = (180. / dlat).floor() as i64;
        for r in 0..=rows {
            let lat = -90. + (r as f64 + 0.5) * 180. / (rows + 1) as f64;
            let circ = std::f64::consts::TAU * R * lat.to_radians().cos();
            let n = (circ / s).ceil().max(1.) as usize;
            for c in 0..n {
                let lon = -180. + (c as f64 + 0.5) * 360. / n as f64;
                if min_mu(lon, lat) >= mu_min {
                    list.push((lon, lat));
                }
            }
        }
    }
    let all = list.len();
    let list: Vec<(usize, (f64, f64))> = list.into_iter().enumerate().skip(first).take(count).collect();
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "lon_deg", &list.iter().map(|(_, c)| c.0).collect::<Vec<_>>())?;
    save_vec(&f, "lat_deg", &list.iter().map(|(_, c)| c.1).collect::<Vec<_>>())?;
    save_vec(&f, "index", &list.iter().map(|(k, _)| *k as f64).collect::<Vec<_>>())?;
    save_vec(&f, "min_incidence_cos", &list.iter().map(|(_, c)| min_mu(c.0, c.1)).collect::<Vec<_>>())?;
    println!("{} centres written ({all} in the full list)", list.len());
    Ok(())
}
