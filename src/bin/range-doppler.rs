// Unfocused range-Doppler: only predicted bulk motion removed; no surface focus or autofocus.
use anyhow::{ensure, Result};
use lunar_sar::*;
use mpi::{
    collective::SystemOperation,
    topology::{Color, SimpleCommunicator},
    traits::*,
};
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
fn cubic(t: &[f64], x: &[f64], v: f64) -> f64 {
    let i = t
        .partition_point(|a| *a <= v)
        .saturating_sub(2)
        .min(t.len() - 4);
    let mut y = 0.;
    for j in i..i + 4 {
        let mut w = 1.;
        for k in i..i + 4 {
            if j != k {
                w *= (v - t[k]) / (t[j] - t[k]);
            }
        }
        y += w * x[j]
    }
    y
}
fn main() -> Result<()> {
    let universe = mpi::initialize().expect("initialize MPI");
    let world = universe.world();
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let result = if a.get(2).map(String::as_str) == Some("--animation") {
        ensure!(
            world.size() >= 16 && world.size() % 16 == 0,
            "animation needs groups of 16 ranks"
        );
        let groups = (world.size() / 16) as usize;
        let group = (world.rank() / 16) as usize;
        let comm = world
            .split_by_color(Color::with_value(group as i32))
            .unwrap();
        (group..24)
            .step_by(groups)
            .try_for_each(|frame| run(p, Some(frame), &comm))
    } else {
        run(p, a.get(2).map(|v| v.parse::<usize>()).transpose()?, &world)
    };
    if let Err(e) = result {
        eprintln!("rank {}: {e:#}", world.rank());
        world.abort(1)
    }
    world.barrier();
    Ok(())
}
fn run(p: &Path, frame: Option<usize>, comm: &SimpleCommunicator) -> Result<()> {
    let g = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let gt = read_vec(&g, "utc_s")?;
    let gn = read_vec(&g, "near_delay_s")?;
    let gc = read_vec(&g, "center_delay_s")?;
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let middle = if let Some(i) = frame {
        ensure!(i < 24, "animation frame outside pre-21 UTC interval");
        inv.iter()
            .map(|e| e.first.utc)
            .fold(f64::INFINITY, f64::min)
            + i as f64 * 600.
            + 300.
    } else {
        let pilot = hdf5::File::open(p.join("profiles-rust/064.h5"))?;
        let pt = read_vec(&pilot, "utc_s")?;
        pt.iter().sum::<f64>() / pt.len() as f64
    };
    let start = middle - 300.;
    let end = middle + 300.;
    let ipp = 0.062;
    let freq = 440e6;
    let nr = 2351;
    let nt = (600f64 / ipp).ceil() as usize;
    let mut iq = vec![C::default(); nt * nr];
    let mut valid = vec![false; nt];
    let mut epoch = None;
    let mut kept = 0;
    let mut skipped = 0;
    let mut compressor = None;
    let mut coverage = vec![0u64; nr];
    let refphase = cubic(&gt, &gc, middle);
    for row in &inv {
        if row.last.utc < start || row.first.utc > end {
            continue;
        }
        let mut f = File::open(&row.path)?;
        let off = if row.first.utc < start {
            locate(&mut f, start)?
        } else {
            0
        };
        f.seek(SeekFrom::Start(off))?;
        while let Some((h, data)) = next_header(&mut f)? {
            f.seek(SeekFrom::Start(data + 8 * h.ns as u64))?;
            if h.utc < start {
                continue;
            }
            if h.utc > end {
                break;
            }
            if h.wave != 0
                || h.freq != freq
                || h.ipp_us != 62000.
                || h.bw != 1
                || h.fs != 4e6
                || h.pulse_us != 2000.
            {
                skipped += 1;
                continue;
            }
            let t0 = *epoch.get_or_insert(h.utc);
            let ti = ((h.utc - t0) / ipp).round() as usize;
            if ti >= nt {
                continue;
            }
            if ti % comm.size() as usize != comm.rank() as usize {
                continue;
            }
            f.seek(SeekFrom::Start(data))?;
            let mut x = read_iq(&mut f, &h)?;
            ensure!(
                ((h.utc - t0) - ti as f64 * ipp).abs() < 5e-5,
                "pulse cadence inconsistent"
            );
            ensure!(!valid[ti], "duplicate pulse");
            let tau = cubic(&gt, &gn, h.utc);
            let center = cubic(&gt, &gc, h.utc);
            let fd = -freq * (cubic(&gt, &gc, h.utc + 0.5) - cubic(&gt, &gc, h.utc - 0.5));
            for (i, v) in x.iter_mut().enumerate() {
                *v *= C::from_polar(
                    1.,
                    -2. * std::f64::consts::PI * fd * (h.front_us * 1e-6 + i as f64 / h.fs),
                );
            }
            if compressor.is_none() {
                compressor = Some(lunar_sar::resample::Compressor::new(&h)?);
            }
            let compressor = compressor.as_ref().unwrap();
            let y = compressor.compress(&x)?;
            let order = (tau / ipp).floor();
            let phase = C::from_polar(1., 2. * std::f64::consts::PI * freq * (center - refphase));
            for ri in 0..nr {
                let range = ri as f64 - 100.;
                let delay = tau + range * 2. / LIGHT - order * ipp;
                let sample = (delay - h.front_us * 1e-6) * h.fs;
                let margin = 32. / y.fs * h.fs;
                if sample >= margin && sample <= (x.len() - y.nref) as f64 - margin {
                    iq[ti * nr + ri] = compressor.sample(&y, sample) * phase;
                    coverage[ri] += 1;
                }
            }
            valid[ti] = true;
            kept += 1;
            if kept % 1000 == 0 && comm.rank() == 0 {
                println!("{kept} pulses {}", stamp(h.utc));
            }
        }
    }
    let mut total = 0u64;
    comm.all_reduce_into(&(kept as u64), &mut total, SystemOperation::sum());
    let kept = total as usize;
    ensure!(kept > 9000, "insufficient 10-minute support: {kept} pulses");
    let flags: Vec<u64> = valid.iter().map(|v| u64::from(*v)).collect();
    let mut all_flags = vec![0u64; nt];
    comm.all_reduce_into(&flags[..], &mut all_flags[..], SystemOperation::sum());
    ensure!(
        all_flags.iter().all(|v| *v <= 1),
        "duplicated MPI pulse ownership"
    );
    let valid: Vec<bool> = all_flags.iter().map(|v| *v == 1).collect();
    let mut all_coverage = vec![0u64; nr];
    comm.all_reduce_into(&coverage[..], &mut all_coverage[..], SystemOperation::sum());
    let send = unsafe { std::slice::from_raw_parts(iq.as_ptr() as *const f64, iq.len() * 2) };
    if comm.rank() != 0 {
        comm.process_at_rank(0)
            .reduce_into(send, SystemOperation::sum());
        return Ok(());
    }
    let mut combined = vec![C::default(); iq.len()];
    let recv = unsafe {
        std::slice::from_raw_parts_mut(combined.as_mut_ptr() as *mut f64, combined.len() * 2)
    };
    comm.process_at_rank(0)
        .reduce_into_root(send, recv, SystemOperation::sum());
    drop(iq);
    let iq = combined;
    let t0 = epoch.unwrap();
    let nt = valid.iter().rposition(|v| *v).unwrap() + 1;
    let df = 1. / (nt as f64 * ipp);
    let group = (0.02 / df).round().max(1.) as usize;
    let nf = nt / group;
    let mut doppler = vec![0.; nf];
    let mut power = vec![0.; nr * nf];
    let weights: Vec<_> = (0..nt)
        .map(|i| 0.5 - 0.5 * (2. * std::f64::consts::PI * i as f64 / (nt - 1) as f64).cos())
        .collect();
    let norm = weights
        .iter()
        .enumerate()
        .filter(|(i, _)| valid[*i])
        .map(|(_, w)| w * w)
        .sum::<f64>();
    let mut plan = rustfft::FftPlanner::new();
    let fft = plan.plan_fft_forward(nt);
    for ri in 0..nr {
        if all_coverage[ri] != kept as u64 {
            power[ri * nf..(ri + 1) * nf].fill(f64::NAN);
            continue;
        }
        let mut z: Vec<_> = (0..nt).map(|i| iq[i * nr + ri] * weights[i]).collect();
        fft.process(&mut z);
        for j in 0..nf {
            let mut v = 0.;
            let mut fd = 0.;
            for k in 0..group {
                let ix = j * group + k;
                let original = (ix + (nt + 1) / 2) % nt;
                v += z[original].norm_sqr() / norm;
                fd += (ix as f64 - (nt / 2) as f64) * df;
            }
            power[ri * nf + j] = v / group as f64;
            doppler[j] = fd / group as f64;
        }
    }
    let output = if let Some(i) = frame {
        std::fs::create_dir_all(p.join("animation"))?;
        p.join(format!("animation/map-{i:03}.h5"))
    } else {
        p.join("range-doppler-rust.h5")
    };
    let h = hdf5::File::create(output)?;
    h.new_dataset::<f64>()
        .shape((nr, nf))
        .deflate(4)
        .create("power")?
        .write_raw(&power)?;
    save_vec(&h, "doppler_hz", &doppler)?;
    save_vec(
        &h,
        "range_from_predicted_leading_edge_km",
        &(0..nr).map(|i| i as f64 - 100.).collect::<Vec<_>>(),
    )?;
    save_vec(&h, "utc_extent_s", &[t0, t0 + (nt - 1) as f64 * ipp])?;
    save_vec(
        &h,
        "pulse_valid",
        &valid[..nt]
            .iter()
            .map(|v| if *v { 1. } else { 0. })
            .collect::<Vec<_>>(),
    )?;
    save_vec(&h, "resolution", &[1., df, group as f64 * df])?;
    save_vec(
        &h,
        "range_support_pulses",
        &all_coverage.iter().map(|v| *v as f64).collect::<Vec<_>>(),
    )?;
    text(&h, "range_interpolation", include_str!("../resample.rs"))?;
    text(&h,"mpi",&format!("{} MPI ranks per frame; disjoint pulses; collective complex-voltage reduction; identical pulse/range support checked",comm.size()))?;
    text(&h, "processing", include_str!("range-doppler.rs"))?;
    text(&h,"motion_compensation","Cubic interpolated DE440 two-way centre delay; mix predicted Doppler before LFM correlation; remove bulk carrier phase; align spherical leading edge. No lunar-surface focusing or autofocus.")?;
    text(&h,"range_response","Downchirp matched filter; 149896.229 Hz total range-filter bandwidth, cosine taper over outer 10 percent of each half-band; Fourier resampling followed by 64-tap Kaiser-sinc fractional sample interpolation. 1 km bins, nominal 1 km range resolution. Only range bins with complete support across all retained pulses enter the Doppler FFT.")?;
    text(&h,"spectral_response","600 s Hann slow-time window; native FFT resolution and displayed power bin width in resolution dataset; negative Doppler receding relative to bulk Moon")?;
    text(&h,"units","uncalibrated squared ADC amplitude; power per native Fourier bin averaged into displayed Doppler bins")?;
    println!(
        "Completed {} to {}; {kept} retained, {skipped} rejected; native df {df}, display df {}",
        stamp(t0),
        stamp(t0 + (nt - 1) as f64 * ipp),
        df * group as f64
    );
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cubic_exact() {
        let t = [0., 1., 2., 3., 4., 5.];
        let x = t.map(|v| v * v * v - 2. * v);
        assert!((cubic(&t, &x, 2.3) - (2.3f64.powi(3) - 4.6)).abs() < 1e-12);
    }
}
