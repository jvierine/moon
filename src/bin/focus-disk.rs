//! Direct point-specific, fractional-delay 20-minute disk backprojection.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, mapping::DiskGrid, resample::Sinc, surface::SurfacePose, *};
use mpi::{collective::SystemOperation, datatype::PartitionMut, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn gathered(w: &impl CommunicatorCollectives, local: &[f64]) -> Vec<f64> {
    let mut counts = vec![0i32; w.size() as usize];
    let count = local.len() as i32;
    w.all_gather_into(&count, &mut counts);
    let mut sum = 0;
    let displs: Vec<i32> = counts
        .iter()
        .map(|n| {
            let d = sum;
            sum += n;
            d
        })
        .collect();
    let mut out = vec![0.; sum as usize];
    {
        let mut partition = PartitionMut::new(&mut out[..], counts, displs);
        w.all_gather_varcount_into(local, &mut partition);
    }
    out
}
fn reduced(w: &impl CommunicatorCollectives, local: &[f64]) -> Option<Vec<f64>> {
    let root = w.process_at_rank(0);
    if w.rank() == 0 {
        let mut out = vec![0.; local.len()];
        root.reduce_into_root(local, &mut out[..], SystemOperation::sum());
        Some(out)
    } else {
        root.reduce_into(local, SystemOperation::sum());
        None
    }
}
fn run(root: &Path, w: &impl CommunicatorCollectives) -> Result<()> {
    ensure!(w.size() == 128, "the complex product has 128 MPI shards");
    let start = std::time::Instant::now();
    let dir = root.join("full-20m");
    let g = hdf5::File::open(dir.join("surface-poses.h5"))?;
    let grid = DiskGrid::read(&g)?;
    let nr = grid.grid[0] as usize;
    let nf = grid.grid[1] as usize;
    let n = 2 * nr * nf;
    let extent = read_vec(&g, "utc_extent_s")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let centre = read_vec(&g, "centre_delay_coefficients")?;
    let poses: Vec<_> = read_vec(&g, "poses")?
        .chunks_exact(45)
        .map(|p| SurfacePose { packed: p.to_vec() })
        .collect();
    let nd = read_vec(&g, "nodes")?;
    let h = hdf5::File::open(dir.join(format!("echoes-{:03}.h5", w.rank())))?;
    let range = read_vec(&h, "coarse_relative_range_grid_km")?;
    let nrange = range[2] as usize;
    let local = h
        .dataset("coarse_re_im")?
        .read_raw::<f32>()?
        .into_iter()
        .map(f64::from)
        .collect::<Vec<_>>();
    let raw = gathered(w, &local);
    drop(local);
    let times = gathered(w, &read_vec(&h, "utc_s")?);
    drop(h);
    ensure!(
        raw.len() == times.len() * nrange * 2,
        "gathered complex layout"
    );
    let data = unsafe { std::slice::from_raw_parts(raw.as_ptr() as *const C, raw.len() / 2) };
    let tinfo: Vec<_> = times
        .iter()
        .map(|t| {
            let q = (t - mid) / 600.;
            (
                q,
                0.5 + 0.5 * (std::f64::consts::PI * q).cos(),
                if *t < mid { 0 } else { 1 },
            )
        })
        .collect();
    let mut sorted = times.clone();
    sorted.sort_by(f64::total_cmp);
    ensure!(
        sorted
            .windows(2)
            .all(|x| (x[1] - x[0] - 0.062).abs() < 5e-5),
        "missing or duplicate pulse in twenty-minute input"
    );
    let sinc = Sinc::new();
    let mut power = vec![0.; n];
    let mut inc = vec![0.; n];
    let mut support = vec![0.; n];
    if w.rank() == 0 {
        println!(
            "{} pulses, {n} grid points, {} MPI ranks; setup {:.2} s",
            times.len(),
            w.size(),
            start.elapsed().as_secs_f64()
        );
    }
    let mut done = 0;
    for pi in (w.rank() as usize..n).step_by(w.size() as usize) {
        let branch = pi / (nr * nf);
        let ir = pi / nf % nr;
        let jf = pi % nf;
        let Some(xyz) = grid.at(ir, jf, branch) else {
            continue;
        };
        let samples: Vec<_> = poses
            .iter()
            .zip(&nd)
            .map(|(p, q)| p.delay(xyz) - eval(&centre, q / 3.))
            .collect();
        let cf = fit(&samples);
        let d0 = eval(&cf, 0.);
        let mut sum = [C::default(); 2];
        let mut weight = [0.; 2];
        for (ti, (q, wt, k)) in tinfo.iter().enumerate() {
            let d = eval(&cf, *q);
            let sample = (d * LIGHT / 2. - range[0]) / range[1];
            if sample < 32. || sample >= nrange as f64 - 32. {
                continue;
            }
            let voltage = sinc.at(&data[ti * nrange..(ti + 1) * nrange], sample);
            if !voltage.re.is_finite() || !voltage.im.is_finite() {
                continue;
            }
            let phase = 2. * std::f64::consts::PI * 440e6 * (d - d0);
            sum[*k] += voltage * C::from_polar(*wt, phase);
            weight[*k] += wt;
        }
        let total = weight[0] + weight[1];
        if weight[0] > 0. && weight[1] > 0. {
            power[pi] = (sum[0] + sum[1]).norm_sqr() / total.powi(2);
            inc[pi] = (sum[0].norm_sqr() / weight[0] + sum[1].norm_sqr() / weight[1]) / total;
            support[pi] = total;
        }
        done += 1;
        if w.rank() == 0 && (done == 100 || done % 4000 == 0) {
            println!(
                "rank 0: {done} valid pixels; {:.1} s elapsed",
                start.elapsed().as_secs_f64()
            );
        }
    }
    let p = reduced(w, &power);
    drop(power);
    let i = reduced(w, &inc);
    drop(inc);
    let s = reduced(w, &support);
    drop(support);
    if w.rank() == 0 {
        let h = hdf5::File::create(dir.join("focused-disk.h5"))?;
        let mut p = p.unwrap();
        let mut inc = i.unwrap();
        let support = s.unwrap();
        let mut coherence = vec![f64::NAN; n];
        let valid = support.iter().filter(|v| **v > 0.).count();
        for j in 0..n {
            if support[j] == 0. {
                p[j] = f64::NAN;
                inc[j] = f64::NAN;
            } else if inc[j] > 0. {
                coherence[j] = p[j] / inc[j];
            }
        }
        for (k, v) in [
            ("focused_power", p),
            ("incoherent_subaperture_power", inc),
            ("subaperture_coherence", coherence),
            ("hann_weight", support),
        ] {
            h.new_dataset::<f64>()
                .shape((2, nr, nf))
                .deflate(4)
                .create(k)?
                .write_raw(&v)?;
        }
        for k in [
            "grid",
            "observer_unit",
            "doppler_axis",
            "branch_north",
            "observer_unit_rate",
            "distance_and_rate_km",
            "utc_extent_s",
            "cached_pose_validation_rad",
            "trajectory_interpolation_validation_rad",
        ] {
            save_vec(&h, k, &read_vec(&g, k)?)?;
        }
        text(&h,"model","Point-specific retarded two-way trajectories on a 1737.4 km sphere; no terrain, autofocus or north/south inversion. Both branch hypotheses retain opposite-branch contributions. 1 km nominal range response, 0.005 Hz Doppler coordinate spacing; output coordinates are a midpoint finite-distance approximation.")?;
        text(&h, "processing", include_str!("focus-disk.rs"))?;
        println!(
            "Saved {valid} supported point-specific disk pixels; {:.1} s total",
            start.elapsed().as_secs_f64()
        );
    }
    Ok(())
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    if let Err(e) = run(Path::new(&a[1]), &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1);
    }
    Ok(())
}
