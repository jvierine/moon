//! Surface backprojection consumes reusable complex echo shards, never raw recordings.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, resample::Sinc, *};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn reduce(comm: &impl CommunicatorCollectives, x: Vec<C>) -> Option<Vec<C>> {
    let send = unsafe { std::slice::from_raw_parts(x.as_ptr() as *const f64, x.len() * 2) };
    let root = comm.process_at_rank(0);
    if comm.rank() == 0 {
        let mut out = vec![C::default(); x.len()];
        let recv =
            unsafe { std::slice::from_raw_parts_mut(out.as_mut_ptr() as *mut f64, out.len() * 2) };
        root.reduce_into_root(send, recv, SystemOperation::sum());
        Some(out)
    } else {
        root.reduce_into(send, SystemOperation::sum());
        None
    }
}
fn psf_at(p: &[C], lag: f64) -> C {
    let x = lag.rem_euclid(p.len() as f64);
    let i = x.floor() as usize;
    let a = x - i as f64;
    p[i] * (1. - a) + p[(i + 1) % p.len()] * a
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    if let Err(e) = run(Path::new(&a[1]), &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1)
    }
    w.barrier();
    Ok(())
}
fn run(p: &Path, w: &impl CommunicatorCollectives) -> Result<()> {
    let dir = p.join("focused-hour");
    let g = hdf5::File::open(dir.join("geometry.h5"))?;
    let extent = read_vec(&g, "utc_extent_s")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let cf = read_vec(&g, "point_delay_coefficients")?;
    let np = cf.len() / 13;
    ensure!(np == 2 * 81 * 161, "patch layout");
    let h = hdf5::File::open(dir.join(format!("echoes-{:03}.h5", w.rank())))?;
    let times = read_vec(&h, "utc_s")?;
    let grid = read_vec(&h, "relative_range_grid_km")?;
    let nr = grid[2] as usize;
    let raw = h.dataset("voltage_re_im")?.read_raw::<f32>()?;
    ensure!(raw.len() == times.len() * nr * 2, "complex echo shape");
    let data: Vec<_> = raw
        .chunks_exact(2)
        .map(|v| C::new(v[0] as f64, v[1] as f64))
        .collect();
    drop(raw);
    let sinc = Sinc::new();
    let response = read_vec(&h, "inverse_filter_response")?;
    let n = response.len();
    let m = n * 8;
    let mut psf = vec![C::default(); m];
    for i in 0..n / 2 {
        psf[i].re = response[i] / n as f64;
    }
    for i in 1..=n / 2 {
        psf[m - i].re = response[n - i] / n as f64;
    }
    rustfft::FftPlanner::new()
        .plan_fft_inverse(m)
        .process(&mut psf);
    let peak = psf[0];
    for v in &mut psf {
        *v /= peak
    }
    let mut images = vec![C::default(); np * 6];
    let mut synthetic = vec![C::default(); np * 2];
    let mut weights = [0.; 6];
    let mut tinfo = vec![];
    for (ti, &t) in times.iter().enumerate() {
        let q = (t - mid) / 1800.;
        let weight = 0.5 + 0.5 * (std::f64::consts::PI * q).cos();
        let block = ((t - extent[0]) / 600.).floor().clamp(0., 5.) as usize;
        weights[block] += weight;
        let target = [
            eval(&cf[6520 * 13..(6520 + 1) * 13], q),
            eval(&cf[(81 * 161 + 6520) * 13..(81 * 161 + 6521) * 13], q),
        ];
        let target0 = [
            eval(&cf[6520 * 13..(6520 + 1) * 13], 0.),
            eval(&cf[(81 * 161 + 6520) * 13..(81 * 161 + 6521) * 13], 0.),
        ];
        let _ = ti;
        tinfo.push((q, weight, block, target, target0));
    }
    let mut all_weights = [0.; 6];
    w.all_reduce_into(&weights, &mut all_weights, SystemOperation::sum());
    for pi in 0..np {
        let c = &cf[pi * 13..(pi + 1) * 13];
        let d0 = eval(c, 0.);
        for (ti, (q, weight, block, target, target0)) in tinfo.iter().enumerate() {
            let d = eval(c, *q);
            let sample = (d * LIGHT / 2. - grid[0]) / grid[1];
            ensure!(
                sample >= 32. && sample < nr as f64 - 32.,
                "point leaves decoded limb strip"
            );
            let phase = C::from_polar(1., 2. * std::f64::consts::PI * 440e6 * (d - d0));
            images[pi * 6 + block] +=
                sinc.at(&data[ti * nr..(ti + 1) * nr], sample) * phase * weight;
            for source in 0..2 {
                let signal = psf_at(&psf, (d - target[source]) * 32e6);
                let ph = C::from_polar(
                    1.,
                    2. * std::f64::consts::PI
                        * 440e6
                        * ((d - d0) - (target[source] - target0[source])),
                );
                synthetic[pi * 2 + source] += signal * ph * weight;
            }
        }
        if pi % 4000 == 0 && w.rank() == 0 {
            println!("focused {pi}/{np} surface points")
        }
    }
    let images = reduce(w, images);
    let synthetic = reduce(w, synthetic);
    if w.rank() != 0 {
        return Ok(());
    }
    let images = images.unwrap();
    let synthetic = synthetic.unwrap();
    let total = all_weights.iter().sum::<f64>();
    for (point, source) in [(6520, 0), (81 * 161 + 6520, 1)] {
        ensure!(
            (synthetic[point * 2 + source] / total - C::new(1., 0.)).norm() < 1e-8,
            "synthetic phase/delay recovery at target centre"
        );
    }
    let (mut focused, mut incoherent, mut coherence) = (vec![], vec![], vec![]);
    for pi in 0..np {
        let sum: C = (0..6).map(|k| images[pi * 6 + k]).sum();
        let inc = (0..6)
            .map(|k| images[pi * 6 + k].norm_sqr() / all_weights[k])
            .sum::<f64>()
            / total;
        focused.push(sum.norm_sqr() / total.powi(2));
        incoherent.push(inc);
        coherence.push(if inc > 0. {
            (sum.norm_sqr() / total.powi(2) / inc).clamp(0., 1.)
        } else {
            0.
        });
    }
    let out = hdf5::File::create(dir.join("focused-maps.h5"))?;
    for (k, v) in [
        ("focused_power", focused),
        ("incoherent_subaperture_power", incoherent),
        ("subaperture_coherence", coherence),
        (
            "synthetic_psf_power",
            synthetic
                .iter()
                .map(|v| v.norm_sqr() / total.powi(2))
                .collect(),
        ),
        ("subaperture_weight", all_weights.to_vec()),
        ("utc_extent_s", extent),
    ] {
        save_vec(&out, k, &v)?;
    }
    for key in [
        "latitude_deg",
        "longitude_east_deg",
        "patch_x_km",
        "patch_y_km",
        "hemisphere",
    ] {
        save_vec(&out, key, &read_vec(&g, key)?)?;
    }
    let real: Vec<_> = images.iter().map(|v| v.re).collect();
    let imag: Vec<_> = images.iter().map(|v| v.im).collect();
    save_vec(&out, "subaperture_sum_real", &real)?;
    save_vec(&out, "subaperture_sum_imag", &imag)?;
    text(&out, "processing", include_str!("focus-hour.rs"))?;
    text(&out,"interpretation","Two spherical northern/southern surface hypotheses. No DEM, autofocus or ambiguity inversion. Coherence ratio is a descriptive six-subaperture statistic, not an unbiased coherence estimate. Synthetic targets at patch centres test same-branch and opposite-branch focusing using the stored inverse-filter response.")?;
    println!(
        "Saved two 81x161 one-hour maps and two-source synthetic PSFs from {} MPI echo shards",
        w.size()
    );
    Ok(())
}
