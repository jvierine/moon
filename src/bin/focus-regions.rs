//! Many >=200 km regional backprojections and measured two-branch impulse responses.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::*, mapping::DiskGrid, resample::Sinc, response, spice::*, surface::SurfacePose, *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn reduce(w: &impl CommunicatorCollectives, x: Vec<C>) -> Option<Vec<C>> {
    let a = unsafe { std::slice::from_raw_parts(x.as_ptr() as *const f64, x.len() * 2) };
    let root = w.process_at_rank(0);
    if w.rank() == 0 {
        let mut out = vec![C::default(); x.len()];
        let b =
            unsafe { std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut f64, out.len() * 2) };
        root.reduce_into_root(a, b, SystemOperation::sum());
        Some(out)
    } else {
        root.reduce_into(a, SystemOperation::sum());
        None
    }
}
fn unit(x: V) -> V {
    mul(x, 1. / norm(x))
}
fn run(
    root: &Path,
    incidence: f64,
    azimuth: f64,
    hourly: bool,
    w: &impl CommunicatorCollectives,
) -> Result<()> {
    ensure!(w.size() == 128, "128 complex shards required");
    ensure!(
        (10. ..=85.).contains(&incidence),
        "supported incidence 10..85 degrees"
    );
    let start = std::time::Instant::now();
    let full = root.join(if hourly { "full-hour" } else { "full-20m" });
    let dir = root.join(format!(
        "{}/incidence-{incidence:02.0}-azimuth-{azimuth:+03.0}",
        if hourly { "regions-1h" } else { "regions-20m" }
    ));
    if w.rank() == 0 {
        std::fs::create_dir_all(&dir)?;
    }
    w.barrier();
    let g = hdf5::File::open(full.join("surface-poses.h5"))?;
    let disk = DiskGrid::read(&g)?;
    let extent = read_vec(&g, "utc_extent_s")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let half = (extent[1] - extent[0]) / 2.;
    ensure!(
        (half - if hourly { 1800. } else { 600. }).abs() < 1e-6,
        "aperture does not match requested duration"
    );
    let centre = read_vec(&g, "centre_delay_coefficients")?;
    let poses: Vec<_> = read_vec(&g, "poses")?
        .chunks_exact(45)
        .map(|p| SurfacePose { packed: p.to_vec() })
        .collect();
    let nd = read_vec(&g, "nodes")?;
    let beta = incidence.to_radians() - (1737.4 / disk.d * incidence.to_radians().sin()).asin();
    let phi = azimuth.to_radians();
    let directions: Vec<_> = [1., -1.]
        .iter()
        .map(|sgn| add(mul(disk.ed, phi.sin()), mul(disk.north, sgn * phi.cos())))
        .collect();
    let along: Vec<_> = [1., -1.]
        .iter()
        .map(|sgn| add(mul(disk.ed, phi.cos()), mul(disk.north, -sgn * phi.sin())))
        .collect();
    let radial: Vec<_> = directions
        .iter()
        .map(|d| unit(add(mul(disk.u, beta.cos()), mul(*d, beta.sin()))))
        .collect();
    let toward: Vec<_> = directions
        .iter()
        .map(|d| unit(add(mul(disk.u, -beta.sin()), mul(*d, beta.cos()))))
        .collect();
    let cf_at = |xyz: V| {
        fit(&poses
            .iter()
            .zip(&nd)
            .map(|(p, q)| p.delay(xyz) - eval(&centre, q * half / 1800.))
            .collect::<Vec<_>>())
    };
    let source: Vec<_> = radial.iter().map(|r| cf_at(mul(*r, 1737.4))).collect();
    let source0: Vec<_> = source.iter().map(|c| eval(c, 0.)).collect();
    let h = hdf5::File::open(full.join(format!("echoes-{:03}.h5", w.rank())))?;
    let times = read_vec(&h, "utc_s")?;
    let mut global_count = 0u64;
    w.all_reduce_into(
        &(times.len() as u64),
        &mut global_count,
        SystemOperation::sum(),
    );
    ensure!(
        times
            .windows(2)
            .all(|t| (t[1] - t[0] - 128. * 0.062).abs() < 5e-5),
        "gap or duplicated pulse in an echo shard"
    );
    ensure!(
        !hourly || global_count == 58065,
        "expected 58065 profiles in the selected hour, got {global_count}"
    );
    let grid = read_vec(&h, "coarse_relative_range_grid_km")?;
    let nr = grid[2] as usize;
    let raw = h.dataset("coarse_re_im")?.read_raw::<f32>()?;
    let data: Vec<_> = raw
        .chunks_exact(2)
        .map(|v| C::new(v[0] as f64, v[1] as f64))
        .collect();
    drop(raw);
    let (psf, gain) = response::coarse_psf(&read_vec(&h, "inverse_filter_response")?);
    drop(h);
    let info: Vec<_> = times
        .iter()
        .map(|t| {
            let q = (t - mid) / half;
            (
                q,
                0.5 + 0.5 * (std::f64::consts::PI * q).cos(),
                if *t < mid { 0 } else { 1 },
            )
        })
        .collect();
    let mut weights = [0f64; 2];
    for (_, wt, k) in &info {
        weights[*k] += wt;
    }
    let mut all_weights = [0f64; 2];
    w.all_reduce_into(&weights[..], &mut all_weights[..], SystemOperation::sum());
    let quad = (6. * half).round() as usize;
    let sinfo: Vec<_> = (0..quad)
        .map(|i| {
            let q = -1. + 2. * (i as f64 + 0.5) / quad as f64;
            let wt = 0.5 + 0.5 * (std::f64::consts::PI * q).cos();
            (q, wt, [eval(&source[0], q), eval(&source[1], q)])
        })
        .collect();
    let sw: f64 = sinfo.iter().map(|v| v.1).sum();
    let nx = 809usize;
    let n = nx * nx * 2;
    let mut images = vec![C::default(); n * 2];
    let mut reference = vec![C::default(); n];
    let mut synthetic = vec![C::default(); n * 2];
    let mut synthetic_reference = vec![C::default(); n];
    let mut support = vec![0.; n * 2];
    let sinc = Sinc::new();
    let mut coordinates = if w.rank() == 0 {
        vec![0.; n * 2]
    } else {
        vec![]
    };
    let mut max_rate = 0f64;
    for pi in 0..n {
        let b = pi / (nx * nx);
        let ix = pi % nx;
        let iy = pi / nx % nx;
        let x = -101. + ix as f64 * 0.25;
        let y = -101. + iy as f64 * 0.25;
        let xyz = mul(
            unit(add(
                mul(radial[b], 1737.4),
                add(mul(along[b], x), mul(toward[b], y)),
            )),
            1737.4,
        );
        let cf = cf_at(xyz);
        let d0 = eval(&cf, 0.);
        let slope: f64 = (1..cf.len())
            .step_by(2)
            .map(|j| {
                if j % 4 == 1 {
                    j as f64 * cf[j]
                } else {
                    -(j as f64) * cf[j]
                }
            })
            .sum();
        if w.rank() == 0 {
            coordinates[pi * 2] = (xyz[2] / 1737.4).asin().to_degrees();
            coordinates[pi * 2 + 1] = xyz[1].atan2(xyz[0]).to_degrees();
        }
        for (ti, (q, wt, k)) in info.iter().enumerate() {
            let d = eval(&cf, *q);
            let position = (d * LIGHT / 2. - grid[0]) / grid[1];
            if position < 32. || position >= nr as f64 - 32. {
                continue;
            }
            let v = sinc.at(&data[ti * nr..(ti + 1) * nr], position);
            if !v.re.is_finite() || !v.im.is_finite() {
                continue;
            }
            images[pi * 2 + k] +=
                v * C::from_polar(*wt, 2. * std::f64::consts::PI * 440e6 * (d - d0));
            reference[pi] += v * C::from_polar(*wt, 2. * std::f64::consts::PI * 440e6 * slope * q);
            support[pi * 2 + k] += wt;
        }
        if pi % w.size() as usize == w.rank() as usize {
            for q in [-1f64, 0., 1.] {
                for sc in &source {
                    let eps = 0.5 / half;
                    let rate = 440e6
                        * ((eval(&cf, q + eps) - eval(&cf, q - eps))
                            - (eval(sc, q + eps) - eval(sc, q - eps)));
                    max_rate = max_rate.max(rate.abs());
                }
            }
            for (q, wt, sd) in &sinfo {
                let d = eval(&cf, *q);
                for s in 0..2 {
                    let lag = d - sd[s];
                    let phase =
                        2. * std::f64::consts::PI * 440e6 * ((d - d0) - (sd[s] - source0[s]));
                    synthetic[pi * 2 + s] +=
                        response::sample(&psf, lag) * C::from_polar(*wt, phase);
                    if s == b {
                        synthetic_reference[pi] += response::sample(&psf, lag)
                            * C::from_polar(
                                *wt,
                                2. * std::f64::consts::PI
                                    * 440e6
                                    * (slope * q - (sd[s] - source0[s])),
                            );
                    }
                }
            }
        }
        if pi % 200000 == 0 && w.rank() == 0 {
            println!(
                "incidence {incidence}: {pi}/{n} pixels; {:.1} s",
                start.elapsed().as_secs_f64()
            );
        }
    }
    let mut bound = 0f64;
    w.all_reduce_into(&max_rate, &mut bound, SystemOperation::max());
    ensure!(
        bound < quad as f64 / (4. * half),
        "synthetic quadrature Nyquist exceeded: {bound} Hz"
    );
    let images = reduce(w, images);
    let reference = reduce(w, reference);
    let synthetic = reduce(w, synthetic);
    let synthetic_reference = reduce(w, synthetic_reference);
    let r = w.process_at_rank(0);
    let mut all_support: Vec<f64> = if w.rank() == 0 {
        vec![0.; support.len()]
    } else {
        vec![]
    };
    if w.rank() == 0 {
        r.reduce_into_root(&support[..], &mut all_support[..], SystemOperation::sum());
    } else {
        r.reduce_into(&support[..], SystemOperation::sum());
    }
    if w.rank() == 0 {
        let images = images.unwrap();
        let synthetic = synthetic.unwrap();
        let reference = reference.unwrap();
        let synthetic_reference = synthetic_reference.unwrap();
        let mut p = vec![f64::NAN; n];
        let mut inc = p.clone();
        let mut coh = p.clone();
        let mut linear_power = p.clone();
        let mut sums = vec![f64::NAN; n * 4];
        for i in 0..n {
            let w0 = all_support[i * 2];
            let w1 = all_support[i * 2 + 1];
            if w0 > 0. && w1 > 0. {
                let total = w0 + w1;
                let a = images[i * 2];
                let b = images[i * 2 + 1];
                p[i] = (a + b).norm_sqr() / total.powi(2);
                linear_power[i] = reference[i].norm_sqr() / total.powi(2);
                inc[i] = (a.norm_sqr() / w0 + b.norm_sqr() / w1) / total;
                coh[i] = if inc[i] > 0. { p[i] / inc[i] } else { f64::NAN };
                sums[i * 4..i * 4 + 4].copy_from_slice(&[a.re, a.im, b.re, b.im]);
            }
        }
        let out = hdf5::File::create(dir.join("patches.h5"))?;
        for (k, v) in [
            ("focused_power", p),
            ("incoherent_subaperture_power", inc),
            ("subaperture_coherence", coh),
            ("curvature_uncorrected_power", linear_power),
        ] {
            out.new_dataset::<f64>()
                .shape((2, nx, nx))
                .deflate(4)
                .create(k)?
                .write_raw(&v)?;
        }
        let ps: Vec<_> = synthetic
            .iter()
            .map(|v| v.norm_sqr() / sw.powi(2))
            .collect();
        let center_pixel = nx * nx / 2;
        for b in 0..2 {
            let peak = ps[(b * nx * nx + center_pixel) * 2 + b];
            ensure!(
                (peak - 1.).abs() < 1e-5,
                "unit-source peak recovery failed: {peak}"
            );
        }
        out.new_dataset::<f64>()
            .shape((2, nx, nx, 2))
            .deflate(4)
            .create("unit_source_response_power")?
            .write_raw(&ps)?;
        let linear_psf: Vec<_> = synthetic_reference
            .iter()
            .map(|v| v.norm_sqr() / sw.powi(2))
            .collect();
        out.new_dataset::<f64>()
            .shape((2, nx, nx))
            .deflate(4)
            .create("curvature_uncorrected_unit_source_power")?
            .write_raw(&linear_psf)?;
        out.new_dataset::<f64>()
            .shape((2, nx, nx, 2))
            .deflate(4)
            .create("latitude_longitude_deg")?
            .write_raw(&coordinates)?;
        out.new_dataset::<f64>()
            .shape((2, nx, nx, 2, 2))
            .deflate(4)
            .create("subaperture_complex_sums")?
            .write_raw(&sums)?;
        save_vec(&out, "output_grid_km", &[-101., 0.25, nx as f64])?;
        save_vec(&out, "utc_extent_s", &extent)?;
        save_vec(&out, "aperture_duration_s", &[2. * half])?;
        save_vec(&out, "number_of_profiles", &[global_count as f64])?;
        save_vec(&out, "centre_incidence_deg", &[incidence])?;
        save_vec(&out, "centre_azimuth_deg", &[azimuth])?;
        save_vec(&out, "coarse_point_peak_voltage_gain", &[gain])?;
        save_vec(&out, "synthetic_quadrature", &[quad as f64, bound])?;
        save_vec(&out, "hann_weight", &all_support)?;
        save_vec(
            &out,
            "centre_surface_xyz_km",
            &radial
                .iter()
                .flat_map(|v| mul(*v, 1737.4))
                .collect::<Vec<_>>(),
        )?;
        text(&out, "processing", include_str!("focus-regions.rs"))?;
        text(&out,"interpretation",&format!("202 by 202 km tangent-plane patches on a sphere, sampled at 250 m. {} minute Hann time aperture, 1 km nominal range response, no spatial patch taper. Every output point has its own retarded delay/carrier-phase history. Two-source PSFs use the stored inverse-filter/range response and independent {quad}-node temporal quadrature. Source index 0 is the northern patch centre, 1 the southern centre, each unit filtered peak voltage. These are two kernel columns, not a full-Moon inversion. Two subapertures each cover {} minutes with the full-aperture Hann weights. The curvature-uncorrected comparison tracks the same per-point range but corrects only linear carrier phase. No DEM or autofocus; no claim of demonstrated real-data sharpness.",half/30.,half/60.))?;
        println!("Saved pair of 202 km patches at {incidence} degrees, 250 m sampling; max synthetic relative Doppler {bound:.4} Hz; {:.1} s",start.elapsed().as_secs_f64());
    }
    Ok(())
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let angle = a.get(2).map(|s| s.parse()).transpose()?.unwrap_or(85.);
    let azimuth = a.get(3).map(|s| s.parse()).transpose()?.unwrap_or(0.);
    let hourly = a.iter().any(|v| v == "--hour");
    if let Err(e) = run(Path::new(&a[1]), angle, azimuth, hourly, &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1);
    }
    Ok(())
}
