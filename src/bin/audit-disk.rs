//! Product integrity, physical response widths and ideal mirror-coordinate leakage.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, mapping::DiskGrid, surface::SurfacePose, *};
use num_complex::Complex64 as C;
use std::path::Path;
fn psf_at(p: &[C], lag: f64) -> C {
    let x = lag.rem_euclid(p.len() as f64);
    let i = x.floor() as usize;
    let a = x - i as f64;
    p[i] * (1. - a) + p[(i + 1) % p.len()] * a
}
fn quantile(v: &[f64], q: f64) -> f64 {
    v[((v.len() - 1) as f64 * q).round() as usize]
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let root = Path::new(&a[1]);
    let dir = root.join("full-20m");
    let h = hdf5::File::open_rw(dir.join("focused-disk.h5"))?;
    for (key,value) in [
        ("schema","moon.focused_disk.v1; arrays ordered branch, relative one-way slant range, midpoint relative Doppler; branch 0 is projected north of the ambiguity line"),
        ("power_units","Squared decoded complex amplitude in arbitrary receiver units; not calibrated radar cross section. Display normalization does not alter stored powers."),
        ("aperture","2026-11-27 19:20:00 to 19:40:00 UTC; Hann amplitude weights. Two ten-minute subapertures use the same full-aperture Hann weights. Coherence ratio is diagnostic, not an unbiased coherence estimate."),
    ] {if !h.attr_names()?.iter().any(|s|s==key){text(&h,key,value)?;}}
    let input = hdf5::File::open(dir.join("echoes-000.h5"))?;
    for key in ["deconvolution", "phase", "coarse_response"] {
        let target = format!("input_{key}");
        if !h.attr_names()?.iter().any(|s| s == &target) {
            let value = input
                .attr(key)?
                .read_scalar::<hdf5::types::VarLenUnicode>()?;
            text(&h, &target, value.as_str())?;
        }
    }
    let hour = hdf5::File::open(root.join("focused-hour/geometry.h5"))?;
    if !h.attr_names()?.iter().any(|s| s == "kernel_manifest") {
        let manifest = hour
            .attr("kernel_manifest")?
            .read_scalar::<hdf5::types::VarLenUnicode>()?;
        text(&h, "kernel_manifest", manifest.as_str())?;
    }
    if !h.link_exists("station_lat_lon_ellipsoid_height_km") {
        save_vec(
            &h,
            "station_lat_lon_ellipsoid_height_km",
            &read_vec(&hour, "station_lat_lon_ellipsoid_height_km")?,
        )?;
    }
    let g = DiskGrid::read(&h)?;
    let power = read_vec(&h, "focused_power")?;
    let coh = read_vec(&h, "subaperture_coherence")?;
    let support = read_vec(&h, "hann_weight")?;
    let n = power.len() / 2;
    let mut alltimes = vec![];
    for rank in 0..128 {
        let file = hdf5::File::open(dir.join(format!("echoes-{rank:03}.h5")))?;
        alltimes.extend(read_vec(&file, "utc_s")?);
    }
    alltimes.sort_by(f64::total_cmp);
    ensure!(
        alltimes
            .windows(2)
            .all(|p| (p[1] - p[0] - 0.062).abs() < 5e-5),
        "pulse gaps or duplicates"
    );
    println!(
        "{} unique pulses: {} to {}",
        alltimes.len(),
        stamp(alltimes[0]),
        stamp(*alltimes.last().unwrap())
    );
    for b in 0..2 {
        let mut p: Vec<_> = power[b * n..(b + 1) * n]
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .collect();
        p.sort_by(f64::total_cmp);
        let mut c: Vec<_> = coh[b * n..(b + 1) * n]
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .collect();
        c.sort_by(f64::total_cmp);
        ensure!(
            p.iter().all(|v| *v >= 0.) && c.iter().all(|v| *v >= 0. && *v <= 1. + 1e-10),
            "power/coherence invariant"
        );
        ensure!(
            power[b * n..(b + 1) * n]
                .iter()
                .zip(&support[b * n..(b + 1) * n])
                .all(|(p, w)| p.is_finite() == (*w > 0.)),
            "missing support mask"
        );
        println!("branch {b}: {} supported pixels; power p50/p99/max {:.6e}/{:.6e}/{:.6e}; coherence p10/p50/p90 {:.4}/{:.4}/{:.4}",p.len(),quantile(&p,0.5),quantile(&p,0.99),quantile(&p,1.),quantile(&c,0.1),quantile(&c,0.5),quantile(&c,0.9));
    }
    let geom = hdf5::File::open(dir.join("surface-poses.h5"))?;
    let poses: Vec<_> = read_vec(&geom, "poses")?
        .chunks_exact(45)
        .map(|p| SurfacePose { packed: p.to_vec() })
        .collect();
    let cc = read_vec(&geom, "centre_delay_coefficients")?;
    let centre0 = eval(&cc, 0.);
    let centre_rate = eval(&cc, 0.5 / 1800.) - eval(&cc, -0.5 / 1800.);
    let mut coordinate_error = [0f64; 2];
    for b in 0..2 {
        for ir in (0..g.grid[0] as usize).step_by(37) {
            for jf in (0..g.grid[1] as usize).step_by(41) {
                let Some(xyz) = g.at(ir, jf, b) else { continue };
                let cf = fit(&poses.iter().map(|p| p.delay(xyz)).collect::<Vec<_>>());
                let r = (eval(&cf, 0.) - centre0) * LIGHT / 2.;
                let fd = -440e6 * (eval(&cf, 0.5 / 600.) - eval(&cf, -0.5 / 600.) - centre_rate);
                coordinate_error[0] =
                    coordinate_error[0].max((r - (g.grid[2] + ir as f64 * g.grid[3])).abs());
                coordinate_error[1] =
                    coordinate_error[1].max((fd - (g.grid[4] + jf as f64 * g.grid[5])).abs());
            }
        }
    }
    ensure!(
        coordinate_error[0] < g.grid[3] && coordinate_error[1] < g.grid[5],
        "midpoint coordinate error exceeds an output cell: {coordinate_error:?}"
    );
    println!(
        "Sampled midpoint coordinate error: {:.6} km, {:.6} Hz",
        coordinate_error[0], coordinate_error[1]
    );
    if !h.link_exists("midpoint_coordinate_max_error_km_hz") {
        save_vec(&h, "midpoint_coordinate_max_error_km_hz", &coordinate_error)?;
    }
    let coeff = |r: f64, f: f64, b: usize| -> Option<Vec<f64>> {
        g.point(r, f, b)
            .map(|xyz| fit(&poses.iter().map(|p| p.delay(xyz)).collect::<Vec<_>>()))
    };
    let first = hdf5::File::open(dir.join("echoes-000.h5"))?;
    let response = read_vec(&first, "inverse_filter_response")?;
    let nn = response.len();
    let m = nn * 8;
    let mut psf = vec![C::default(); m];
    for i in 0..nn {
        let freq = i.min(nn - i) as f64 * 4e6 / nn as f64;
        let cutoff = LIGHT / 4.;
        let w = if freq <= 0.9 * cutoff {
            1.
        } else if freq >= cutoff {
            0.
        } else {
            0.5 + 0.5 * (std::f64::consts::PI * (freq - 0.9 * cutoff) / (0.1 * cutoff)).cos()
        };
        let j = if i <= nn / 2 { i } else { m - (nn - i) };
        psf[j].re = response[i] * w;
    }
    rustfft::FftPlanner::new()
        .plan_fft_inverse(m)
        .process(&mut psf);
    let peak = psf[0];
    for v in &mut psf {
        *v /= peak;
    }
    let ideal = |source: &[f64], target: &[f64]| -> f64 {
        let mut sum = C::default();
        let mut weights = 0.;
        let dt0 = eval(target, 0.) - eval(source, 0.);
        for j in 0..1024 {
            let q = -1. + 2. * (j as f64 + 0.5) / 1024.;
            let weight = 0.5 + 0.5 * (std::f64::consts::PI * q).cos();
            let dt = eval(target, q) - eval(source, q);
            sum += psf_at(&psf, dt * 32e6)
                * C::from_polar(weight, 2. * std::f64::consts::PI * 440e6 * (dt - dt0));
            weights += weight;
        }
        sum.norm_sqr() / weights.powi(2)
    };
    let out = hdf5::File::create(dir.join("ideal-point-responses.h5"))?;
    let mut curves = vec![];
    let mut location = vec![];
    let mut leakage = vec![];
    let mut fwhm = vec![];
    let mut surface_fwhm = vec![];
    for r in [-1500., -1000., -500., -100.] {
        for b in 0..2 {
            let source = coeff(r, 0., b).unwrap();
            let mirror = coeff(r, 0., 1 - b).unwrap();
            let leak = ideal(&source, &mirror);
            leakage.push(leak);
            location.extend([r, b as f64]);
            let mut widths = vec![];
            for axis in 0..2 {
                let step = if axis == 0 { 0.05 } else { 0.00005 };
                let count = if axis == 0 { 401 } else { 401 };
                let mut curve = vec![];
                for j in 0..count {
                    let offset = (j as f64 - (count / 2) as f64) * step;
                    let target = if axis == 0 {
                        coeff(r + offset, 0., b)
                    } else {
                        coeff(r, offset, b)
                    };
                    curve.push(target.map(|c| ideal(&source, &c)).unwrap_or(f64::NAN));
                }
                let center = count / 2;
                let mut lo = center;
                let mut hi = center;
                while lo > 0 && curve[lo - 1] >= 0.5 {
                    lo -= 1;
                }
                while hi + 1 < count && curve[hi + 1] >= 0.5 {
                    hi += 1;
                }
                let crossing = |i: usize, j: usize| {
                    let a = curve[i];
                    let b = curve[j];
                    i as f64 + (0.5 - a) / (b - a) * (j as f64 - i as f64)
                };
                let left = if lo > 0 {
                    crossing(lo, lo - 1)
                } else {
                    f64::NAN
                };
                let right = if hi + 1 < count {
                    crossing(hi, hi + 1)
                } else {
                    f64::NAN
                };
                widths.push((right - left) * step);
                curves.extend(curve);
            }
            println!("ideal source r={r} km branch={b}: range FWHM {:.3} km, Doppler FWHM {:.6} Hz, mirror-coordinate power {:.2} dB",widths[0],widths[1],10.*leak.log10());
            for axis in 0..2 {
                let delta = widths[axis] / 2.;
                let (lo, hi) = if axis == 0 {
                    (g.point(r - delta, 0., b), g.point(r + delta, 0., b))
                } else {
                    (g.point(r, -delta, b), g.point(r, delta, b))
                };
                let distance = match (lo, hi) {
                    (Some(a), Some(b)) => {
                        1737.4
                            * (a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>() / 1737.4f64.powi(2))
                                .clamp(-1., 1.)
                                .acos()
                    }
                    _ => f64::NAN,
                };
                surface_fwhm.push(distance);
            }
            fwhm.extend(widths);
        }
    }
    save_vec(&out, "source_range_km_and_branch", &location)?;
    save_vec(&out, "normalized_power_curves", &curves)?;
    save_vec(&out, "mirror_coordinate_power", &leakage)?;
    save_vec(&out, "range_km_doppler_hz_fwhm", &fwhm)?;
    save_vec(
        &out,
        "surface_fwhm_km_range_and_doppler_directions",
        &surface_fwhm,
    )?;
    save_vec(&out, "curve_offsets", &[401., -10., 0.05, -0.01, 0.00005])?;
    text(&out,"interpretation","Ideal twenty-minute Hann aperture, spherical point targets, stored regularized inverse response with 149896.229 Hz cosine-tapered band limit. Mirror-coordinate leakage is at the same approximate midpoint range/Doppler in the opposite branch; it is not the maximum over that branch. Missing real receive support, terrain and propagation errors are not simulated.")?;
    text(&out, "processing", include_str!("audit-disk.rs"))?;
    Ok(())
}
