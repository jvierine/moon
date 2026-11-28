use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, spice::*, surface::SurfacePose, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let root = Path::new(&a[1]);
    let hourly = a.iter().any(|v| v == "--hour");
    let half = if hourly { 1800. } else { 600. };
    let directory = root.join(if hourly { "full-hour" } else { "full-20m" });
    std::fs::create_dir_all(&directory)?;
    let s = Spice::new(
        a.get(2).map(String::as_str).unwrap_or(
            "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",
        ),
        &root.join("kernels"),
        "de442s.bsp",
    )?;
    let hour = hdf5::File::open(root.join("focused-hour/geometry.h5"))?;
    let extent = read_vec(&hour, "utc_extent_s")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let nd = nodes(if hourly { 13 } else { 7 });
    let mut all = vec![];
    let mut error = 0f64;
    for q in &nd {
        let et = s.et(mid + half * q)?;
        let p = SurfacePose::new(&s, et)?;
        for j in 0..128 {
            let z = -1. + 2. * (j as f64 + 0.5) / 128.;
            let az = j as f64 * 2.399963229728653;
            let xyz = [
                1737.4 * (1. - z * z).sqrt() * az.cos(),
                1737.4 * (1. - z * z).sqrt() * az.sin(),
                1737.4 * z,
            ];
            error = error.max(
                (p.delay(xyz) - s.surface(et, xyz)?).abs() * 440e6 * 2. * std::f64::consts::PI,
            );
        }
        all.extend(p.packed);
    }
    ensure!(error < 0.1, "cached retarded geometry phase error {error}");
    let poses: Vec<_> = all
        .chunks_exact(45)
        .map(|v| SurfacePose { packed: v.to_vec() })
        .collect();
    let mut interpolation = 0f64;
    for j in 0..256 {
        let z = -1. + 2. * (j as f64 + 0.5) / 256.;
        let az = j as f64 * 2.399963229728653;
        let xyz = [
            1737.4 * (1. - z * z).sqrt() * az.cos(),
            1737.4 * (1. - z * z).sqrt() * az.sin(),
            1737.4 * z,
        ];
        let cf = fit(&poses.iter().map(|p| p.delay(xyz)).collect::<Vec<_>>());
        for q in [-0.83, 0.17, 0.73] {
            interpolation = interpolation.max(
                (eval(&cf, q) - s.surface(s.et(mid + half * q)?, xyz)?).abs()
                    * 440e6
                    * 2.
                    * std::f64::consts::PI,
            );
        }
    }
    ensure!(
        interpolation < 0.1,
        "full-disk trajectory interpolation error {interpolation}"
    );
    let h = hdf5::File::create(directory.join("surface-poses.h5"))?;
    save_vec(&h, "poses", &all)?;
    save_vec(&h, "nodes", &nd)?;
    save_vec(&h, "utc_extent_s", &[mid - half, mid + half])?;
    save_vec(
        &h,
        "centre_delay_coefficients",
        &read_vec(&hour, "centre_delay_coefficients")?,
    )?;
    let g = hdf5::File::open(root.join("full-20m/facets.h5"))?;
    for k in [
        "grid",
        "observer_unit",
        "doppler_axis",
        "branch_north",
        "observer_unit_rate",
        "distance_and_rate_km",
    ] {
        save_vec(&h, k, &read_vec(&g, k)?)?;
    }
    save_vec(&h, "cached_pose_validation_rad", &[error])?;
    save_vec(
        &h,
        "trajectory_interpolation_validation_rad",
        &[interpolation],
    )?;
    text(&h,"model","Second-order Moon translation, lunar rotation and transmitter-site motion about centre retarded epochs; full point-specific uplink/downlink iterations; DE442s, MOON_ME, 1737.4 km sphere; no terrain")?;
    text(&h, "processing", include_str!("export-surface-poses.rs"))?;
    let manifest = hour
        .attr("kernel_manifest")?
        .read_scalar::<hdf5::types::VarLenUnicode>()?;
    text(&h, "kernel_manifest", manifest.as_str())?;
    save_vec(
        &h,
        "station_lat_lon_ellipsoid_height_km",
        &read_vec(&hour, "station_lat_lon_ellipsoid_height_km")?,
    )?;
    println!("{} minute cached poses: {} holdouts, max {error} rad; trajectory interpolation: 768 holdouts, max {interpolation} rad",half/30.,nd.len()*128);
    Ok(())
}
