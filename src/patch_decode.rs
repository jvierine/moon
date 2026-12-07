use crate::{
    cheby::{eval, fit},
    spice::{mul, Spice},
    *,
};
use crate::{native_lfm as deconvolve, patch_focus::frame};
use anyhow::{ensure, Result};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
pub fn decode(
    root: &Path,
    w: &mpi::topology::SimpleCommunicator,
    cfg: &crate::patch_focus::Config,
) -> Result<()> {
    ensure!(w.size() as usize == cfg.shards, "decode MPI shard count");
    let start = cfg.epoch;
    let end = start + cfg.blocks as f64 * 600.;
    let geometry = hdf5::File::open(root.join("sector-states.h5"))?;
    let gt = read_vec(&geometry, "prediction_utc_s")?;
    let gn = read_vec(&geometry, "near_delay_s")?;
    let gf = read_vec(&geometry, "doppler_hz")?;
    let inv: Vec<Entry> =
        serde_json::from_slice(&std::fs::read(root.join("inventory-rust.json"))?)?;
    std::fs::create_dir_all(root.join(&cfg.echo_dir))?;
    let mut times = vec![];
    let mut gates = vec![];
    let mut fdv = vec![];
    // Echoes are appended to a chunked, resizable dataset every FLUSH pulses, so memory stays
    // bounded at any bandwidth.
    const FLUSH: usize = 256;
    let out = hdf5::File::create(root.join(&cfg.echo_dir).join(format!("rank-{:03}.h5", w.rank())))?;
    let mut echo: Option<hdf5::Dataset> = None;
    let mut written = 0usize;
    let mut iq = Vec::<f32>::new();
    let mut els = vec![];
    let mut source = Vec::<u32>::new();
    let mut offsets = Vec::<u64>::new();
    let mut filter = None;
    let mut ns = 0;
    let mut curve = vec![0.; 2501];
    let mut counts = vec![0f64; 2501];
    for (fi, e) in inv.iter().enumerate() {
        if e.last.utc < start || e.first.utc >= end {
            continue;
        }
        let mut f = File::open(&e.path)?;
        while let Some((h, data)) = next_header(&mut f)? {
            f.seek(SeekFrom::Start(data + 8 * h.ns as u64))?;
            if h.utc < start {
                continue;
            }
            if h.utc >= end {
                break;
            }
            ensure!(
                h.fs == cfg.fs
                    && h.bandwidth()? == if cfg.fs == 400e3 { 300e3 } else { cfg.fs }
                    && h.freq == cfg.fc
                    && h.pulse_us == 2000.
                    && h.ipp_us == cfg.ipp * 1e6,
                "changed experiment layout"
            );
            let k = ((h.utc - start) / cfg.ipp).round() as usize;
            if k % w.size() as usize != w.rank() as usize {
                continue;
            }
            f.seek(SeekFrom::Start(data))?;
            let mut x = read_iq(&mut f, &h)?;
            let fd = interp(&gt, &gf, h.utc);
            let gate = h.front_us * 1e-6;
            for (i, v) in x.iter_mut().enumerate() {
                *v *= C::from_polar(1., -std::f64::consts::TAU * fd * (gate + i as f64 / h.fs));
            }
            if filter.is_none() {
                filter = Some(deconvolve::Deconvolver::new(&h)?);
            }
            let y = filter.as_ref().unwrap().apply(&x)?;
            if ns == 0 {
                ns = y.len();
            }
            ensure!(y.len() == ns, "changed gate length");
            let near = interp(&gt, &gn, h.utc);
            let order = (near / cfg.ipp).floor();
            for (i, z) in y.iter().enumerate() {
                let r = (gate + i as f64 / h.fs + order * cfg.ipp - near) * LIGHT / 2.;
                let bin = (r + 250.).floor() as isize;
                if bin >= 0 && (bin as usize) < 2501 {
                    curve[bin as usize] += z.norm_sqr();
                    counts[bin as usize] += 1.;
                }
                iq.extend([z.re as f32, z.im as f32]);
            }
            times.push(h.utc);
            if times.len() - written == FLUSH {
                append(&out, &mut echo, &mut iq, &mut written, times.len(), ns)?;
            }
            gates.push(gate);
            fdv.push(fd);
            els.push(h.el);
            source.push(fi as u32);
            offsets.push(data);
        }
    }
    ensure!(!times.is_empty(), "no pulses on rank");
    append(&out, &mut echo, &mut iq, &mut written, times.len(), ns)?;
    let h = out;
    for (name, v) in [
        ("utc_s", times.clone()),
        ("gate_start_s", gates),
        ("removed_doppler_hz", fdv),
        ("sample_rate_hz", vec![cfg.fs]),
        ("carrier_hz", vec![cfg.fc]),
        ("ipp_s", vec![cfg.ipp]),
        ("elevation_deg", els),
    ] {
        save_vec(&h, name, &v)?;
    }
    h.new_dataset::<u32>()
        .shape(source.len())
        .create("source_file_index")?
        .write_raw(&source)?;
    h.new_dataset::<u64>()
        .shape(offsets.len())
        .create("source_data_offset")?
        .write_raw(&offsets)?;
    let d = filter.unwrap();
    save_vec(
        &h,
        "inverse_filter_response_re_im",
        &d.response
            .iter()
            .flat_map(|z| [z.re, z.im])
            .collect::<Vec<_>>(),
    )?;
    save_vec(&h, "filter_regularization", &[d.regularization])?;
    text(&h,"processing","Native-bandwidth downchirp Tikhonov inverse filter; 10 percent spectral edge taper; no extra bandwidth reduction. Stored at native input sample rate. Positive Doppler approaching; bulk Doppler removed using gate-start plus sample time. No slow-time phase removed. Complete pulse support only. IQ source Q,I converted to I+jQ.")?;
    let mut total = vec![0.; 2501];
    let mut num = vec![0.; 2501];
    w.all_reduce_into(&curve[..], &mut total[..], SystemOperation::sum());
    w.all_reduce_into(&counts[..], &mut num[..], SystemOperation::sum());
    let n = times.len() as u64;
    let mut nt = 0u64;
    w.all_reduce_into(&n, &mut nt, SystemOperation::sum());
    if w.rank() == 0 {
        let h = hdf5::File::create(root.join("decoded-profile.h5"))?;
        save_vec(
            &h,
            "range_from_predicted_leading_edge_km",
            &(0..2501).map(|i| i as f64 - 250.).collect::<Vec<_>>(),
        )?;
        save_vec(
            &h,
            "decoded_power",
            &total
                .iter()
                .zip(num)
                .map(|(p, n)| if n > 0. { p / n } else { f64::NAN })
                .collect::<Vec<_>>(),
        )?;
        save_vec(&h, "pulse_count", &[nt as f64])?;
        println!("Decoded {nt} native-bandwidth pulses");
    }
    Ok(())
}
/// Appends the buffered rows (pulses written..upto) of complex_echo (pulse, sample, re/im).
fn append(f: &hdf5::File, ds: &mut Option<hdf5::Dataset>, iq: &mut Vec<f32>, written: &mut usize, upto: usize, ns: usize) -> Result<()> {
    if upto == *written {
        return Ok(());
    }
    if ds.is_none() {
        *ds = Some(f.new_dataset::<f32>().chunk((16, ns, 2)).shape((0.., ns, 2)).create("complex_echo")?);
    }
    let d = ds.as_ref().unwrap();
    ensure!(iq.len() == (upto - *written) * ns * 2, "echo buffer size");
    d.resize((upto, ns, 2))?;
    let a = ndarray::ArrayView3::from_shape((upto - *written, ns, 2), &iq[..])?;
    d.write_slice(&a, (*written..upto, .., ..))?;
    iq.clear();
    *written = upto;
    Ok(())
}
pub fn geometry(root: &Path, cfg: &crate::patch_focus::Config) -> Result<()> {
    let start = cfg.epoch;
    let lib = std::env::var("CSPICE_LIBRARY")?;
    let s = Spice::new(&lib, &root.join("kernels"), "de442s.bsp")?;
    let mut frames = vec![];
    let mut mids = vec![];
    let mut velocity = vec![];
    for b in 0..cfg.blocks {
        let mid = start + (b as f64 + 0.5) * 600.;
        for k in 0..13 {
            let utc = mid + 300. * (std::f64::consts::PI * (k as f64 + 0.5) / 13.).cos();
            frames.extend(frame::Frame::prepare(&s, s.et(utc)?)?.data);
        }
        let m = frame::Frame::prepare(&s, s.et(mid)?)?;
        mids.extend(m.data);
        let a = frame::Frame::prepare(&s, s.et(mid - 0.5)?)?.view();
        let c = frame::Frame::prepare(&s, s.et(mid + 0.5)?)?.view();
        velocity.extend((0..3).map(|j| c[j] - a[j]));
    }
    // Independent direct-CSPICE checks include terrain radii and receive-epoch folding.
    let mut max_phase = 0f64;
    for b in 0..cfg.blocks {
        for (lon, lat, height) in [
            (-11.36_f64, -43.31_f64, 0.),
            (-15., -40., -3.),
            (-7., -47., 4.),
        ] {
            let (lo, la) = (lon.to_radians(), lat.to_radians());
            let p = mul(
                [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
                1737.4 + height,
            );
            let cf = fit(&frames[b * 13 * 36..(b + 1) * 13 * 36]
                .chunks_exact(36)
                .map(|v| {
                    frame::Frame {
                        data: v.try_into().unwrap(),
                    }
                    .delay_with_ipp(p, cfg.ipp)
                })
                .collect::<Vec<_>>());
            for x in [-0.83, -0.37, 0.13, 0.69, 0.94] {
                let utc = start + (b as f64 + 0.5) * 600. + 300. * x;
                let et = s.et(utc)?;
                let mut tau = 2.4f64;
                for _ in 0..5 {
                    tau = s.surface(et + tau.rem_euclid(cfg.ipp), p)?;
                }
                max_phase =
                    max_phase.max((eval(&cf, x) - tau).abs() * std::f64::consts::TAU * cfg.fc);
            }
        }
    }
    ensure!(max_phase < 0.1, "geometry holdout phase {max_phase}");
    {
        let h = hdf5::File::create(root.join("sector-states.h5"))?;
        save_vec(&h, "frames", &frames)?;
        save_vec(&h, "mid_frames", &mids)?;
        save_vec(&h, "view_velocity", &velocity)?;
        save_vec(&h, "holdout_max_phase_rad", &[max_phase])?;
        save_vec(&h, "epoch_utc_s", &[cfg.epoch])?;
        save_vec(&h, "span_s", &[cfg.blocks as f64 * 600.])?;
        save_vec(&h, "carrier_hz", &[cfg.fc])?;
        save_vec(&h, "sample_rate_hz", &[cfg.fs])?;
        save_vec(&h, "ipp_s", &[cfg.ipp])?;
        save_vec(&h, "echo_shards", &[cfg.shards as f64])?;
        let mut ts = vec![];
        let mut near = vec![];
        let mut fd = vec![];
        for i in 0..=cfg.blocks * 120 {
            let utc = start + i as f64 * 5.;
            let et = s.et(utc)?;
            ts.push(utc);
            near.push(s.echo(et, 1)?);
            fd.push(-cfg.fc * (s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?));
        }
        save_vec(&h, "prediction_utc_s", &ts)?;
        save_vec(&h, "near_delay_s", &near)?;
        save_vec(&h, "doppler_hz", &fd)?;
        println!("Geometry max phase error {max_phase:.6} rad");
    }
    Ok(())
}
