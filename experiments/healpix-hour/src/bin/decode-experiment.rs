// Reusable, full-bandwidth complex LFM deconvolution. No slow-time phase focusing.
use anyhow::{ensure, Result};
use lunar_sar::*;
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
fn main() -> Result<()> {
    let universe = mpi::initialize().unwrap();
    let world = universe.world();
    let args: Vec<_> = std::env::args().collect();
    let p = Path::new(&args[1]);
    let result = run(p, &world);
    if let Err(e) = result {
        eprintln!("rank {}: {e:#}", world.rank());
        world.abort(1)
    }
    world.barrier();
    Ok(())
}
fn run(p: &Path, world: &mpi::topology::SimpleCommunicator) -> Result<()> {
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58Z")?.timestamp() as f64;
    let end = chrono::DateTime::parse_from_rfc3339("2026-11-27T21:00:00Z")?.timestamp() as f64;
    let mid = (start+end)*0.5;
    let dir = p.join("experiment-1652-2100/echoes");
    std::fs::create_dir_all(&dir)?;
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let g = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let gt = read_vec(&g, "utc_s")?;
    let gn = read_vec(&g, "near_delay_s")?;
    let gc = read_vec(&g, "center_delay_s")?;
    let ns = 72000usize;
    let mut iq = Vec::<f32>::with_capacity((((end-start)/0.062/world.size() as f64).ceil() as usize + 32) * ns * 2);
    let (mut times, mut fronts, mut doppler, mut src, mut offsets) =
        (vec![], vec![], vec![], Vec::<u32>::new(), Vec::<u64>::new());
    let mut filter = None;
    let nprof = 46001usize;
    let mut psum = vec![0.; nprof];
    let mut pcount = vec![0.; nprof];
    let mut noise_sum = 0.;
    let mut noise_n = 0u64;
    for (fi, row) in inv.iter().enumerate() {
        if !row.path.contains("SY_2026_11_28_00_50_49.dat1-1-")
            || row.last.utc < start
            || row.first.utc >= end
        {
            continue;
        }
        let mut f = File::open(&row.path)?;
        let off = if row.first.utc < start {
            locate(&mut f, start - 1.)?
        } else {
            0
        };
        f.seek(SeekFrom::Start(off))?;
        while let Some((h, data)) = next_header(&mut f)? {
            f.seek(SeekFrom::Start(data + 8 * h.ns as u64))?;
            if h.utc < start {
                continue;
            }
            if h.utc >= end {
                break;
            }
            if !(h.wave == 0
                    && h.fs == 4e6
                    && h.bw == 1
                    && h.freq == 440e6
                    && h.ipp_us == 62000.
                    && h.pulse_us == 2000.) { continue; }
            let index = ((h.utc - start) / 0.062).floor() as usize;
            if index % world.size() as usize != world.rank() as usize {
                continue;
            }
            f.seek(SeekFrom::Start(data))?;
            let mut x = read_iq(&mut f, &h)?;
            let fd = -h.freq * (interp(&gt, &gc, h.utc + 0.5) - interp(&gt, &gc, h.utc - 0.5));
            for (i, v) in x.iter_mut().enumerate() {
                *v *= C::from_polar(
                    1.,
                    -2. * std::f64::consts::PI * fd * (h.front_us * 1e-6 + i as f64 / h.fs),
                );
            }
            if filter.is_none() {
                filter = Some(lunar_sar::deconvolve::Deconvolver::new(&h)?);
            }
            let y = filter.as_ref().unwrap().apply(&x)?;
            ensure!(y.len() >= ns, "changed receive support");
            let tau = interp(&gt, &gn, h.utc);
            let order = (tau / 0.062).floor();
            for (i, v) in y[..ns].iter().enumerate() {
                let range =
                    (h.front_us * 1e-6 + i as f64 / h.fs + order * 0.062 - tau) * LIGHT / 2.;
                if (h.utc - mid).abs() < 2. {
                    let k = ((range + 100.) / 0.05).floor() as isize;
                    if k >= 0 && (k as usize) < nprof {
                        psum[k as usize] += v.norm_sqr();
                        pcount[k as usize] += 1.;
                    }
                }
                if range > 2000. && range < 2200. && i % 8 == 0 {
                    noise_sum += v.norm_sqr();
                    noise_n += 1;
                }
                iq.push(v.re as f32);
                iq.push(v.im as f32);
            }
            times.push(h.utc);
            fronts.push(h.front_us * 1e-6);
            doppler.push(fd);
            src.push(fi as u32);
            offsets.push(data - 1024);
        }
    }
    ensure!(!times.is_empty(), "rank has no pulses");
    let tmp = dir.join(format!("rank-{:03}.partial.h5", world.rank()));
    let out = hdf5::File::create(&tmp)?;
    out.new_dataset::<f32>()
        .shape((times.len(), ns, 2))
        .chunk((1, ns, 2))
        .create("complex_echo")?
        .write_raw(&iq)?;
    save_vec(&out, "utc_s", &times)?;
    save_vec(&out, "gate_start_s", &fronts)?;
    save_vec(&out, "removed_doppler_hz", &doppler)?;
    out.new_dataset_builder()
        .with_data(&src)
        .create("source_index")?;
    out.new_dataset_builder()
        .with_data(&offsets)
        .create("source_header_byte_offset")?;
    save_vec(&out, "sample_rate_hz", &[4e6])?;
    save_vec(&out, "carrier_hz", &[440e6])?;
    save_vec(&out, "ipp_s", &[0.062])?;
    text(&out,"phase_convention","Raw carrier phase retained; fast-time factor exp(-i*2*pi*fd*(gate_start+i/fs)) applied before inverse filtering. Focusing must restore +fd*q and apply geometric +carrier*tau. No bulk slow-time phase or range alignment applied.")?;
    text(&out,"filter","Stabilized frequency-domain inverse of 2 ms/4 MHz downchirp; regularization 0.001 times median reference spectral power; outer 10% half-band cosine taper; point-response peak normalized to one. Native 4 MHz delay grid; complex float32 real,imag.")?;
    text(&out, "implementation", include_str!("decode-experiment.rs"))?;
    text(&out, "deconvolution", include_str!("../deconvolve.rs"))?;
    text(
        &out,
        "source_files",
        &serde_json::to_string(&inv.iter().map(|e| &e.path).collect::<Vec<_>>())?,
    )?;
    if world.rank() == 0 {
        let d = filter.as_ref().unwrap();
        save_vec(
            &out,
            "filter_real",
            &d.kernel.iter().map(|v| v.re).collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "filter_imag",
            &d.kernel.iter().map(|v| v.im).collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "point_response_real",
            &d.response.iter().map(|v| v.re).collect::<Vec<_>>(),
        )?;
    }
    drop(out);
    std::fs::rename(tmp, dir.join(format!("rank-{:03}.h5", world.rank())))?;
    let mut all_sum = vec![0.; nprof];
    let mut all_count = vec![0.; nprof];
    world.all_reduce_into(&psum[..], &mut all_sum[..], SystemOperation::sum());
    world.all_reduce_into(&pcount[..], &mut all_count[..], SystemOperation::sum());
    let local = [noise_sum, noise_n as f64, times.len() as f64];
    let mut total = [0.; 3];
    world.all_reduce_into(&local, &mut total, SystemOperation::sum());
    if world.rank() == 0 {
        let h = hdf5::File::create(p.join("experiment-1652-2100/decoded-profile.h5"))?;
        save_vec(
            &h,
            "range_from_leading_edge_km",
            &(0..nprof)
                .map(|i| -100. + (i as f64 + 0.5) * 0.05)
                .collect::<Vec<_>>(),
        )?;
        save_vec(
            &h,
            "power",
            &(0..nprof)
                .map(|i| {
                    if all_count[i] > 0. {
                        all_sum[i] / all_count[i]
                    } else {
                        f64::NAN
                    }
                })
                .collect::<Vec<_>>(),
        )?;
        save_vec(&h, "noise_power", &[total[0] / total[1]])?;
        save_vec(&h, "utc_extent_s", &[start, end])?;
        save_vec(&h, "pulse_count", &[total[2]])?;
        save_vec(&h, "profile_utc_s", &[mid - 2., mid + 2.])?;
        println!(
            "Full-bandwidth reusable echoes: {} pulses, {} MPI ranks, noise {}",
            total[2],
            world.size(),
            total[0] / total[1]
        );
    }
    Ok(())
}
