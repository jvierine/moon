//! Regional hourly backprojection and two-branch coupling probes, retaining complex sums.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::*,
    mapping::DiskGrid,
    reference_frame::{receive_folded, TimeBasis},
    resample::{LowbandSinc16, Sinc},
    response,
    scattering::EmpiricalProfile,
    spice::*,
    surface::SurfacePose,
    terrain::Terrain,
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn reduce(w: &impl CommunicatorCollectives, x: Vec<C>) -> Option<Vec<C>> {
    let a = unsafe { std::slice::from_raw_parts(x.as_ptr() as *const f64, x.len() * 2) };
    let r = w.process_at_rank(0);
    if w.rank() == 0 {
        let mut out = vec![C::default(); x.len()];
        let b =
            unsafe { std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut f64, out.len() * 2) };
        r.reduce_into_root(a, b, SystemOperation::sum());
        Some(out)
    } else {
        r.reduce_into(a, SystemOperation::sum());
        None
    }
}
fn unit(x: V) -> V {
    mul(x, 1. / norm(x))
}
struct Row {
    q: f64,
    weight: f64,
    block: usize,
    basis: TimeBasis,
    centre: [f64; 3],
    fold: f64,
    fd: f64,
    amp_index: usize,
    amp_fraction: f64,
}
fn gain_at(g: &[f64; 17], q: f64) -> f64 {
    let x = ((q + 1.) * 8.).clamp(0., 16.);
    let i = (x.floor() as usize).min(15);
    let a = x - i as f64;
    g[i] * (1. - a) + g[i + 1] * a
}
struct Quad {
    row: Row,
    source: [(f64, f64); 2],
    source_gain_inverse: [f64; 2],
    source_phasor: [C; 2],
}
fn run(
    root: &Path,
    inc: f64,
    az: f64,
    hourly: bool,
    fine: bool,
    dem: bool,
    w: &impl CommunicatorCollectives,
) -> Result<()> {
    ensure!(w.size() == 128, "128 input shards");
    ensure!(
        (10. ..=85.).contains(&inc) && az.abs() <= 60.,
        "unsupported patch centre"
    );
    ensure!(!fine || hourly, "fine batch uses one-hour data");
    ensure!(hourly, "production regional maps require --hour");
    let start = std::time::Instant::now();
    let full = root.join(if hourly { "full-hour" } else { "full-20m" });
    let family = match (hourly, fine, dem) {
        (true, true, true) => "regions-1h-fine-dem",
        (true, true, false) => "regions-1h-fine-sphere",
        (true, false, _) => "regions-1h-referenced",
        _ => "regions-20m-referenced",
    };
    let dir = root.join(format!("{family}/incidence-{inc:02.0}-azimuth-{az:+03.0}"));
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
        "requested aperture mismatch"
    );
    let centre = read_vec(&g, "centre_delay_coefficients")?;
    let nd = read_vec(&g, "nodes")?;
    let poses: Vec<_> = read_vec(&g, "poses")?
        .chunks_exact(45)
        .map(|x| SurfacePose { packed: x.to_vec() })
        .collect();
    let transform = FitMatrix::new(nd.len());
    let terrain = if dem {
        Some(Terrain::open(&root.join("dem"))?)
    } else {
        None
    };
    let surface = |x: V| terrain.as_ref().map(|t| t.point(x)).unwrap_or(x);
    let beta = inc.to_radians() - (1737.4 / disk.d * inc.to_radians().sin()).asin();
    let phi = az.to_radians();
    let directions: Vec<_> = [1., -1.]
        .iter()
        .map(|s| add(mul(disk.ed, phi.sin()), mul(disk.north, s * phi.cos())))
        .collect();
    let along: Vec<_> = [1., -1.]
        .iter()
        .map(|s| add(mul(disk.ed, phi.cos()), mul(disk.north, -s * phi.sin())))
        .collect();
    let radial: Vec<_> = directions
        .iter()
        .map(|d| unit(add(mul(disk.u, beta.cos()), mul(*d, beta.sin()))))
        .collect();
    let toward: Vec<_> = directions
        .iter()
        .map(|d| unit(add(mul(disk.u, -beta.sin()), mul(*d, beta.cos()))))
        .collect();
    let history = |xyz: V| {
        transform.apply(
            &poses
                .iter()
                .zip(&nd)
                .map(|(p, q)| p.delay(xyz) - eval(&centre, q * half / 1800.))
                .collect::<Vec<_>>(),
        )
    };
    let law_file = hdf5::File::open(full.join("empirical-profile.h5"))?;
    let law = EmpiricalProfile::from_product(&law_file)?;
    let sigma_ref = law.value(45f64.to_radians()).unwrap();
    let obs_node: Vec<_> = poses.iter().map(|p| p.mean_observer_body()).collect();
    let obs_cf: Vec<_> = (0..3)
        .map(|j| transform.apply(&obs_node.iter().map(|v| v[j]).collect::<Vec<_>>()))
        .collect();
    let observer = |q: f64| {
        [
            eval(&obs_cf[0], q),
            eval(&obs_cf[1], q),
            eval(&obs_cf[2], q),
        ]
    };
    let obs_times: Vec<_> = (0..17).map(|k| observer(-1. + k as f64 / 8.)).collect();
    let amplitude = |xyz: V, obs: V| {
        let los = sub(obs, xyz);
        let range = norm(los);
        let mu = xyz.iter().zip(los).map(|(x, y)| x * y).sum::<f64>() / (norm(xyz) * range);
        let theta = mu.clamp(-1., 1.).acos();
        law.value(theta)
            .map(|sigma| (sigma_ref / sigma).sqrt() * (range / norm(obs)).powi(2))
            .unwrap_or(f64::NAN)
    };
    let gain_history = |xyz: V| {
        let mut a = [0.; 17];
        for k in 0..17 {
            a[k] = amplitude(xyz, obs_times[k]);
        }
        a
    };
    let source_xyz: Vec<_> = radial.iter().map(|r| surface(mul(*r, 1737.4))).collect();
    let source: Vec<_> = source_xyz.iter().map(|p| history(*p)).collect();
    let source0: Vec<_> = source.iter().map(|p| eval(p, 0.)).collect();
    let source_gain: Vec<_> = source_xyz.iter().map(|p| gain_history(*p)).collect();
    ensure!(
        source_gain.iter().flatten().all(|v| v.is_finite()),
        "source centres lie outside measured scattering support"
    );
    let h = hdf5::File::open(full.join(format!("echoes-{:03}.h5", w.rank())))?;
    let times = read_vec(&h, "utc_s")?;
    ensure!(
        times
            .windows(2)
            .all(|t| (t[1] - t[0] - 128. * 0.062).abs() < 5e-5),
        "pulse cadence"
    );
    let mut profiles = 0u64;
    w.all_reduce_into(&(times.len() as u64), &mut profiles, SystemOperation::sum());
    ensure!(
        !hourly || profiles == 58065,
        "expected full-hour 58065 pulses, got {profiles}"
    );
    let grid = read_vec(&h, "coarse_relative_range_grid_km")?;
    ensure!(
        grid[1] == 0.5,
        "short interpolation requires the 0.5 km, 1 km-bandlimited complex product"
    );
    let nr = grid[2] as usize;
    let raw = h.dataset("coarse_re_im")?.read_raw::<f32>()?;
    let data: Vec<_> = raw
        .chunks_exact(2)
        .map(|p| C::new(p[0] as f64, p[1] as f64))
        .collect();
    drop(raw);
    let fd = read_vec(&h, "removed_doppler_hz")?;
    let (psf, gain) = response::coarse_psf(&read_vec(&h, "inverse_filter_response")?);
    drop(h);
    let make_row = |q: f64, recorded_fd: Option<f64>| {
        let c = TimeBasis::new(q * half / 1800., 1800., centre.len()).state(&centre);
        let f = recorded_fd.unwrap_or_else(|| {
            -440e6
                * (eval(&centre, q * half / 1800. + 0.5 / 1800.)
                    - eval(&centre, q * half / 1800. - 0.5 / 1800.))
        });
        Row {
            q,
            weight: 0.5 + 0.5 * (std::f64::consts::PI * q).cos(),
            block: if q < 0. { 0 } else { 1 },
            basis: TimeBasis::new(q, half, nd.len()),
            centre: c,
            fold: c[0].rem_euclid(0.062),
            fd: f,
            amp_index: (((q + 1.) * 8.).floor() as usize).min(15),
            amp_fraction: ((q + 1.) * 8.).clamp(0., 16.)
                - (((q + 1.) * 8.).floor() as usize).min(15) as f64,
        }
    };
    let rows: Vec<_> = times
        .iter()
        .zip(&fd)
        .map(|(t, f)| make_row((t - mid) / half, Some(*f)))
        .collect();
    let local_weight: f64 = rows.iter().map(|r| r.weight).sum();
    let mut complete_weight = 0f64;
    w.all_reduce_into(&local_weight, &mut complete_weight, SystemOperation::sum());
    let nq = (6. * half).round() as usize;
    let quad: Vec<_> = (0..nq)
        .map(|i| {
            let r = make_row(-1. + 2. * (i as f64 + 0.5) / nq as f64, None);
            let s = [
                receive_folded(
                    r.basis.state(&source[0]),
                    r.centre,
                    r.fold,
                    source0[0],
                    r.fd,
                ),
                receive_folded(
                    r.basis.state(&source[1]),
                    r.centre,
                    r.fold,
                    source0[1],
                    r.fd,
                ),
            ];
            let inverse = [
                1. / gain_at(&source_gain[0], r.q),
                1. / gain_at(&source_gain[1], r.q),
            ];
            Quad {
                row: r,
                source: s,
                source_gain_inverse: inverse,
                source_phasor: [
                    C::from_polar(1., -2. * std::f64::consts::PI * 440e6 * s[0].1),
                    C::from_polar(1., -2. * std::f64::consts::PI * 440e6 * s[1].1),
                ],
            }
        })
        .collect();
    let sw: f64 = quad.iter().map(|x| x.row.weight).sum();
    let dx = if fine { 0.05 } else { 0.25 };
    let dy = 0.25;
    let nx = if fine { 4041 } else { 809 };
    let ny = 809;
    let per = nx * ny;
    let n = per * 2;
    let mut images = vec![C::default(); n * 2];
    let mut normalized = vec![C::default(); n * 2];
    let mut reference = vec![C::default(); n];
    let mut synth = vec![C::default(); n * 2];
    let mut synth_normalized = vec![C::default(); n * 2];
    let mut synth_ref = vec![C::default(); n];
    let mut support = vec![0.; n * 2];
    let mut noise_gain = vec![0f64; n];
    let mut normalized_valid = if w.rank() == 0 { vec![0u8; n] } else { vec![] };
    let mut coords = if w.rank() == 0 {
        vec![0.; n * 2]
    } else {
        vec![]
    };
    let mut height = if w.rank() == 0 { vec![0f32; n] } else { vec![] };
    let sinc = Sinc::new();
    let fast = LowbandSinc16::new();
    let mut bound = 0f64;
    let mut gain_error = 0f64;
    for pi in 0..n {
        let b = pi / per;
        let ix = pi % nx;
        let iy = pi / nx % ny;
        let x = -101. + ix as f64 * dx;
        let y = -101. + iy as f64 * dy;
        let xyz = surface(mul(
            unit(add(
                mul(radial[b], 1737.4),
                add(mul(along[b], x), mul(toward[b], y)),
            )),
            1737.4,
        ));
        let cf = history(xyz);
        let d0 = eval(&cf, 0.);
        let gains = gain_history(xyz);
        let gains_valid = gains.iter().all(|v| v.is_finite());
        if w.rank() == 0 {
            normalized_valid[pi] = u8::from(gains_valid);
            if gains_valid && pi % 16000 == 0 {
                let truth = amplitude(xyz, observer(0.37));
                gain_error = gain_error.max((gain_at(&gains, 0.37) / truth - 1.).abs());
            }
        }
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
            coords[pi * 2] = (xyz[2] / norm(xyz)).asin().to_degrees();
            coords[pi * 2 + 1] = xyz[1].atan2(xyz[0]).to_degrees();
            height[pi] = ((norm(xyz) - 1737.4) * 1000.) as f32;
        }
        for (ti, r) in rows.iter().enumerate() {
            let state = r.basis.state(&cf);
            let (delay, phase) = receive_folded(state, r.centre, r.fold, d0, r.fd);
            let sample = (delay * LIGHT / 2. - grid[0]) / grid[1];
            if sample < 32. || sample >= nr as f64 - 32. {
                continue;
            }
            let values = &data[ti * nr..(ti + 1) * nr];
            let v = if fine {
                fast.at(values, sample)
            } else {
                sinc.at(values, sample)
            };
            if !v.re.is_finite() || !v.im.is_finite() {
                continue;
            }
            let focused = v * C::from_polar(r.weight, 2. * std::f64::consts::PI * 440e6 * phase);
            images[pi * 2 + r.block] += focused;
            if gains_valid {
                let g = gains[r.amp_index] * (1. - r.amp_fraction)
                    + gains[r.amp_index + 1] * r.amp_fraction;
                normalized[pi * 2 + r.block] += focused * g;
                noise_gain[pi] += r.weight * r.weight * g * g;
            }
            if !fine {
                let linear = slope * r.q + phase - (state[0] - d0);
                reference[pi] +=
                    v * C::from_polar(r.weight, 2. * std::f64::consts::PI * 440e6 * linear);
            }
            support[pi * 2 + r.block] += r.weight;
        }
        if pi % w.size() as usize == w.rank() as usize {
            for q in [-1., 0., 1.] {
                let basis = TimeBasis::new(q, half, nd.len());
                let state = basis.state(&cf);
                for s in &source {
                    bound = bound.max((state[1] - basis.state(s)[1]).abs() * 440e6 + 0.001);
                }
            }
            for q in &quad {
                let r = &q.row;
                let state = r.basis.state(&cf);
                let (delay, phase) = receive_folded(state, r.centre, r.fold, d0, r.fd);
                let empirical_gain = gains[r.amp_index] * (1. - r.amp_fraction)
                    + gains[r.amp_index + 1] * r.amp_fraction;
                let target_phasor =
                    C::from_polar(r.weight, 2. * std::f64::consts::PI * 440e6 * phase);
                for s in 0..2 {
                    let amplitude = response::sample(&psf, delay - q.source[s].0);
                    let z = amplitude * target_phasor * q.source_phasor[s];
                    synth[pi * 2 + s] += z;
                    if gains_valid {
                        synth_normalized[pi * 2 + s] +=
                            z * empirical_gain * q.source_gain_inverse[s];
                    }
                    if s == b && !fine {
                        let linear = slope * r.q + phase - (state[0] - d0);
                        synth_ref[pi] += amplitude
                            * C::from_polar(
                                r.weight,
                                2. * std::f64::consts::PI * 440e6 * (linear - q.source[s].1),
                            );
                    }
                }
            }
        }
        if pi % 400000 == 0 && w.rank() == 0 {
            println!(
                "{inc} deg {az:+} az: {pi}/{n} points; {:.1} s",
                start.elapsed().as_secs_f64()
            );
        }
    }
    let mut max_rate = 0f64;
    let mut max_gain_error = 0f64;
    w.all_reduce_into(&gain_error, &mut max_gain_error, SystemOperation::max());
    ensure!(
        max_gain_error < 0.005,
        "sampled empirical amplitude interpolation error {max_gain_error}"
    );
    w.all_reduce_into(&bound, &mut max_rate, SystemOperation::max());
    ensure!(
        max_rate < nq as f64 / (4. * half),
        "synthetic quadrature alias bound {max_rate}"
    );
    let images = reduce(w, images);
    let normalized = reduce(w, normalized);
    let reference = reduce(w, reference);
    let synth = reduce(w, synth);
    let synth_normalized = reduce(w, synth_normalized);
    let synth_ref = reduce(w, synth_ref);
    let r = w.process_at_rank(0);
    let mut summed_noise_gain: Vec<f64> = if w.rank() == 0 { vec![0.; n] } else { vec![] };
    if w.rank() == 0 {
        r.reduce_into_root(
            &noise_gain[..],
            &mut summed_noise_gain[..],
            SystemOperation::sum(),
        );
    } else {
        r.reduce_into(&noise_gain[..], SystemOperation::sum());
    }
    drop(noise_gain);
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
        let reference = reference.unwrap();
        let synth = synth.unwrap();
        let normalized = normalized.unwrap();
        let synth_normalized = synth_normalized.unwrap();
        let synth_ref = synth_ref.unwrap();
        let mut power = vec![f64::NAN; n];
        let mut linear = power.clone();
        let mut incoherent = power.clone();
        let mut coherence = power.clone();
        let mut normalized_power = power.clone();
        let mut normalized_noise = power.clone();
        let receiver_noise = read_vec(&law_file, "normalization")?[0];
        let mut sums = vec![f64::NAN; n * 4];
        for i in 0..n {
            let a = images[i * 2];
            let b = images[i * 2 + 1];
            let w0 = all_support[i * 2];
            let w1 = all_support[i * 2 + 1];
            if w0 > 0. && w1 > 0. {
                let total = w0 + w1;
                power[i] = (a + b).norm_sqr() / total.powi(2);
                if normalized_valid[i] > 0 {
                    normalized_power[i] =
                        (normalized[i * 2] + normalized[i * 2 + 1]).norm_sqr() / total.powi(2);
                }
                if normalized_valid[i] > 0 {
                    normalized_noise[i] = receiver_noise * summed_noise_gain[i] / total.powi(2);
                }
                if !fine {
                    linear[i] = reference[i].norm_sqr() / total.powi(2);
                }
                incoherent[i] = (a.norm_sqr() / w0 + b.norm_sqr() / w1) / total;
                coherence[i] = if incoherent[i] > 0. {
                    power[i] / incoherent[i]
                } else {
                    f64::NAN
                };
                sums[i * 4..i * 4 + 4].copy_from_slice(&[a.re, a.im, b.re, b.im]);
            }
        }
        let ps: Vec<_> = synth.iter().map(|x| x.norm_sqr() / sw.powi(2)).collect();
        let center = per / 2;
        for b in 0..2 {
            ensure!(
                (ps[(b * per + center) * 2 + b] - 1.).abs() < 1e-5,
                "unit-source peak"
            );
        }
        let min_support = all_support
            .chunks_exact(2)
            .map(|w| (w[0] + w[1]) / complete_weight)
            .fold(1f64, f64::min);
        let tmp = dir.join("patches.tmp.h5");
        let out = hdf5::File::create(&tmp)?;
        save_vec(&out, "minimum_aperture_weight_fraction", &[min_support])?;
        save_vec(&out, "reference_source_variance_per_km2", &[sigma_ref])?;
        save_vec(&out, "kernel_scale_per_km2", &[sigma_ref * gain * gain])?;
        for (key, value) in [
            ("focused_power", power),
            ("scattering_normalized_power", normalized_power),
            ("scattering_normalized_noise_power", normalized_noise),
            ("curvature_uncorrected_power", linear),
            ("incoherent_subaperture_power", incoherent),
            ("subaperture_coherence", coherence),
            (
                "curvature_uncorrected_unit_source_power",
                synth_ref
                    .iter()
                    .map(|x| {
                        if fine {
                            f64::NAN
                        } else {
                            x.norm_sqr() / sw.powi(2)
                        }
                    })
                    .collect(),
            ),
        ] {
            out.new_dataset::<f64>()
                .shape((2, ny, nx))
                .deflate(4)
                .create(key)?
                .write_raw(&value)?;
        }
        for (key, value, shape) in [
            (
                "empirical_source_response_complex",
                synth_normalized
                    .iter()
                    .flat_map(|z| [z.re / sw, z.im / sw])
                    .collect(),
                vec![2, ny, nx, 2, 2],
            ),
            (
                "normalized_subaperture_complex_sums",
                (0..n)
                    .flat_map(|i| {
                        let a = normalized[i * 2];
                        let b = normalized[i * 2 + 1];
                        if normalized_valid[i] > 0 {
                            [a.re, a.im, b.re, b.im]
                        } else {
                            [f64::NAN; 4]
                        }
                    })
                    .collect(),
                vec![2, ny, nx, 2, 2],
            ),
            (
                "empirical_source_response_power",
                synth_normalized
                    .iter()
                    .enumerate()
                    .map(|(j, x)| {
                        if normalized_valid[j / 2] > 0 {
                            x.norm_sqr() / sw.powi(2)
                        } else {
                            f64::NAN
                        }
                    })
                    .collect(),
                vec![2, ny, nx, 2],
            ),
            ("unit_source_response_power", ps, vec![2, ny, nx, 2]),
            ("latitude_longitude_deg", coords, vec![2, ny, nx, 2]),
            ("subaperture_complex_sums", sums, vec![2, ny, nx, 2, 2]),
        ] {
            out.new_dataset::<f64>()
                .shape(shape)
                .deflate(4)
                .create(key)?
                .write_raw(&value)?;
        }
        out.new_dataset::<u8>()
            .shape((2, ny, nx))
            .deflate(4)
            .create("scattering_normalization_support")?
            .write_raw(&normalized_valid)?;
        save_vec(&out, "scattering_profile_angles_rad", &law.angle)?;
        save_vec(&out, "scattering_profile_log_variance", &law.log_power)?;
        save_vec(
            &out,
            "observer_body_coefficients",
            &obs_cf.iter().flatten().copied().collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "amplitude_interpolation_validation",
            &[17., max_gain_error],
        )?;
        text(&out,"scattering_normalization","Per-pulse complex voltage multiplied by sqrt(sigma_eff(45deg)/sigma_eff(theta(t))) and relative range^2. The directly measured hourly profile is used, with 17 temporal amplitude nodes and sampled interpolation validation. Raw complex sums and powers retained. Empirical source-response kernels include target normalization/source normalization ratio before coherent summation. Normalized noise propagates the measured hourly off-Moon receiver variance through the squared amplitude/time weights. This changes amplitude/noise weights, not propagation phase or detection SNR. Local facet normals and shadowing are not modeled.")?;
        out.new_dataset::<f32>()
            .shape((2, ny, nx))
            .deflate(4)
            .create("terrain_height_m")?
            .write_raw(&height)?;
        for (key, value) in [
            ("patch_shape", vec![2., ny as f64, nx as f64]),
            ("patch_x_grid_km", vec![-101., dx, nx as f64]),
            ("patch_y_grid_km", vec![-101., dy, ny as f64]),
            ("utc_extent_s", extent),
            ("aperture_duration_s", vec![2. * half]),
            ("number_of_profiles", vec![profiles as f64]),
            ("centre_incidence_deg", vec![inc]),
            ("centre_azimuth_deg", vec![az]),
            ("coarse_point_peak_voltage_gain", vec![gain]),
            ("synthetic_quadrature", vec![nq as f64, max_rate]),
            ("hann_weight", all_support),
            (
                "centre_surface_xyz_km",
                source_xyz.into_iter().flatten().collect(),
            ),
        ] {
            save_vec(&out, key, &value)?;
        }
        text(&out, "processing", include_str!("focus-regions.rs"))?;
        text(
            &out,
            "receive_reference",
            include_str!("../reference_frame.rs"),
        )?;
        text(&out,"interpretation",&format!("{} minute Hann aperture, no spatial patch taper. Full receive-epoch delay and recorded fast-time Doppler deramp reference; Complex64 accumulation. Two half-aperture subapertures. 202 km tangent-plane spans; x/y spacing {dx}/{dy} km is sampling, not resolution. Two source-centre response probes include opposite-branch defocus; not a full-Moon inversion. No autofocus or terrain shadow model.",half/30.))?;
        if let Some(t) = terrain {
            text(&out, "terrain_label", &t.label)?;
            text(&out,"terrain_frame","LOLA LDEM_64 V3.1, 473.802 m/pixel, ME/polar axis DE421. Loaded DE440 ME421-aligned SPICE frame differs by at most 0.534 m over 2000..2040 per its kernel documentation. Radial heights used for phase/range, not terrain shadowing or local facet-normal scattering.")?;
        } else {
            text(
                &out,
                "terrain_frame",
                "1737.4 km sphere; zero terrain elevation",
            )?;
        }
        if let Ok(manifest) = g.attr("kernel_manifest") {
            let v = manifest.read_scalar::<hdf5::types::VarLenUnicode>()?;
            text(&out, "kernel_manifest", v.as_str())?;
        }
        drop(out);
        std::fs::rename(tmp, dir.join("patches.h5"))?;
        println!("Saved {profiles} pulse, {} minute pair; {nx} by {ny} samples per 202 km patch; DEM={dem}; {:.1} s",half/30.,start.elapsed().as_secs_f64());
    }
    Ok(())
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let inc = a.get(2).map(|x| x.parse()).transpose()?.unwrap_or(85.);
    let az = a.get(3).map(|x| x.parse()).transpose()?.unwrap_or(0.);
    let hourly = a.iter().any(|x| x == "--hour");
    let fine = a.iter().any(|x| x == "--fine");
    let dem = a.iter().any(|x| x == "--dem");
    if let Err(e) = run(Path::new(&a[1]), inc, az, hourly, fine, dem, &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1);
    }
    Ok(())
}
