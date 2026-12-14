//! Common-grid coverage and local radar/LROC registration for a FAST mosaic.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use ndarray::Ix2;
use std::path::Path;

fn edge(data: &[f32], w: usize, h: usize, logarithmic: bool) -> Vec<f32> {
    let mut out = vec![f32::NAN; data.len()];
    let convert = |v: f32| {
        if logarithmic {
            if v > 0. {
                v.ln()
            } else {
                f32::NAN
            }
        } else {
            v
        }
    };
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            let i = y * w + x;
            let dx = convert(data[i + 1]) - convert(data[i - 1]);
            let dy = convert(data[i + w]) - convert(data[i - w]);
            out[i] = dx.hypot(dy);
        }
    }
    out
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    ensure!(
        args.len() == 4,
        "usage: fast-south-qa MOSAIC_H5 WAC_H5 OUTPUT_H5"
    );
    let radar = hdf5::File::open(&args[1])?;
    let optical = hdf5::File::open(&args[2])?;
    for field in ["half_width_km", "pixel_km", "centre_lon_lat_deg"] {
        let a = read_vec(&radar, field)?;
        let b = read_vec(&optical, field)?;
        ensure!(
            a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-6),
            "different map grids in {field}"
        );
    }
    let dx = read_vec(&radar, "pixel_km")?[0];
    let half = read_vec(&radar, "half_width_km")?[0];
    let shape = radar.dataset("oc_power")?.shape();
    ensure!(shape.len() == 2 && shape[0] == shape[1]);
    let n = shape[0];
    let wac_ds = optical.dataset("wac_dn")?;
    ensure!(wac_ds.shape() == shape);
    let wanted = |km: f64| ((km + half) / dx).round().clamp(0., n as f64) as usize;
    let (x0, x1, y0, y1) = (wanted(-1950.), wanted(1950.), 0, wanted(-950.));
    let (w, h) = (x1 - x0, y1 - y0);
    ensure!(w > 120 && h > 120);
    let crop = |dataset: hdf5::Dataset| -> Result<Vec<f32>> {
        ensure!(dataset.shape() == shape);
        Ok(dataset
            .read_slice::<f32, _, Ix2>((y0..y1, x0..x1))?
            .into_raw_vec_and_offset()
            .0)
    };
    let oc = crop(radar.dataset("oc_power")?)?;
    let sc = crop(radar.dataset("sc_power")?)?;
    let wac = crop(wac_ds)?;
    let joint = oc
        .iter()
        .zip(&sc)
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .count();
    println!(
        "South crop: {} finite OC, {} finite SC, {joint} common pixels",
        oc.iter().filter(|v| v.is_finite()).count(),
        sc.iter().filter(|v| v.is_finite()).count()
    );
    let optical_edge = edge(&wac, w, h, false);
    let temp = Path::new(&args[3]).with_extension("tmp.h5");
    let out = hdf5::File::create_excl(&temp)?;
    for (name, v) in [("oc_power", &oc), ("sc_power", &sc), ("wac_dn", &wac)] {
        out.new_dataset::<f32>()
            .shape((h, w))
            .deflate(3)
            .create(name)?
            .write_raw(v)?;
    }
    for (field, val) in [
        ("pixel_km", dx),
        ("x0_km", x0 as f64 * dx - half),
        ("y0_km", y0 as f64 * dx - half),
    ] {
        save_vec(&out, field, &[val])?;
    }
    save_vec(
        &out,
        "centre_lon_lat_deg",
        &read_vec(&radar, "centre_lon_lat_deg")?,
    )?;
    save_vec(&out, "common_finite_pixels", &[joint as f64])?;
    for (name, data) in [("oc_registration", &oc), ("sc_registration", &sc)] {
        let radar_edge = edge(data, w, h, true);
        let mut records = Vec::new();
        for y in (60..h - 60).step_by(96) {
            for x in (60..w - 60).step_by(96) {
                let mut best = (f64::NEG_INFINITY, 0, 0, 0);
                for dy in -6..=6 {
                    for dx in -6..=6 {
                        let (mut sa, mut sb, mut aa, mut bb, mut ab, mut k) =
                            (0., 0., 0., 0., 0., 0u32);
                        for j in (y - 40..y + 40).step_by(3) {
                            for i in (x - 40..x + 40).step_by(3) {
                                let a = f64::from(radar_edge[j * w + i]);
                                let b = f64::from(
                                    optical_edge[(j as isize + dy) as usize * w
                                        + (i as isize + dx) as usize],
                                );
                                if a.is_finite() && b.is_finite() {
                                    sa += a;
                                    sb += b;
                                    aa += a * a;
                                    bb += b * b;
                                    ab += a * b;
                                    k += 1;
                                }
                            }
                        }
                        if k < 480 {
                            continue;
                        }
                        let m = k as f64;
                        let r =
                            (ab - sa * sb / m) / ((aa - sa * sa / m) * (bb - sb * sb / m)).sqrt();
                        if r > best.0 {
                            best = (r, dx, dy, k);
                        }
                    }
                }
                if best.0.is_finite() {
                    records.push([
                        (x + x0) as f64 * dx - half,
                        (y + y0) as f64 * dx - half,
                        -best.1 as f64 * dx,
                        -best.2 as f64 * dx,
                        best.0,
                        best.3 as f64,
                    ]);
                }
            }
        }
        let mut offsets: Vec<_> = records
            .iter()
            .filter(|r| r[4] >= 0.2 && r[2].abs() < 6. * dx && r[3].abs() < 6. * dx)
            .map(|r| r[2].hypot(r[3]))
            .collect();
        offsets.sort_by(f64::total_cmp);
        println!(
            "{name}: {} candidate tiles, {} interior peaks at r>=0.2, median displacement {:?} km",
            records.len(),
            offsets.len(),
            offsets.get(offsets.len() / 2)
        );
        let flat: Vec<_> = records.iter().flatten().copied().collect();
        out.new_dataset::<f64>()
            .shape((records.len(), 6))
            .create(name)?
            .write_raw(&flat)?;
    }
    text(&out,"registration_columns","east_km, north_km, radar_minus_LROC_east_km, radar_minus_LROC_north_km, normalized_edge_correlation, valid_pixel_pairs. Integer search up to six cells; low correlations and boundary maxima are diagnostic only.")?;
    text(&out,"radiometry","OC and SC are relative powers in separate receiver-noise units. Absolute cross section and calibrated CPR require channel calibration.")?;
    drop(out);
    std::fs::rename(temp, Path::new(&args[3]))?;
    Ok(())
}
