use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    spice::{mul, Spice},
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
#[path = "patch_support/deconvolve300.rs"]
mod deconvolve;
#[path = "patch_support/frame300.rs"]
mod frame;
fn run(root: &Path, w: &mpi::topology::SimpleCommunicator) -> Result<()> {
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-26T18:00:00Z")?.timestamp() as f64;
    let end = start + 1800.;
    let geometry = hdf5::File::open(root.join("sector-states.h5"))?;
    let gt = read_vec(&geometry, "prediction_utc_s")?;
    let gn = read_vec(&geometry, "near_delay_s")?;
    let gf = read_vec(&geometry, "doppler_hz")?;
    let inv: Vec<Entry> =
        serde_json::from_slice(&std::fs::read(root.join("inventory-rust.json"))?)?;
    std::fs::create_dir_all(root.join("echoes"))?;
    let mut times = vec![];
    let mut gates = vec![];
    let mut fdv = vec![];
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
                h.fs == 400e3
                    && h.bandwidth()? == 300e3
                    && h.freq == 440e6
                    && h.pulse_us == 2000.
                    && h.ipp_us == 63000.,
                "changed experiment layout"
            );
            let k = ((h.utc - start) / 0.063).round() as usize;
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
            let order = (near / 0.063).floor();
            for (i, z) in y.iter().enumerate() {
                let r = (gate + i as f64 / h.fs + order * 0.063 - near) * LIGHT / 2.;
                let bin = (r + 250.).floor() as isize;
                if bin >= 0 && (bin as usize) < 2501 {
                    curve[bin as usize] += z.norm_sqr();
                    counts[bin as usize] += 1.;
                }
                iq.extend([z.re as f32, z.im as f32]);
            }
            times.push(h.utc);
            gates.push(gate);
            fdv.push(fd);
            els.push(h.el);
            source.push(fi as u32);
            offsets.push(data);
        }
    }
    ensure!(!times.is_empty(), "no pulses on rank");
    let h = hdf5::File::create(root.join(format!("echoes/rank-{:03}.h5", w.rank())))?;
    h.new_dataset::<f32>()
        .shape((times.len(), ns, 2))
        .create("complex_echo")?
        .write_raw(&iq)?;
    for (name, v) in [
        ("utc_s", times.clone()),
        ("gate_start_s", gates),
        ("removed_doppler_hz", fdv),
        ("sample_rate_hz", vec![400e3]),
        ("carrier_hz", vec![440e6]),
        ("ipp_s", vec![0.063]),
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
    text(&h,"processing","Native 300 kHz downchirp Tikhonov inverse filter; 10 percent spectral edge taper; no extra bandwidth reduction. Stored at native 400 kHz sample rate. Positive Doppler approaching; bulk Doppler removed using gate-start plus sample time. No slow-time phase removed. Complete pulse support only. IQ source Q,I converted to I+jQ.")?;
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
fn geometry(root: &Path) -> Result<()> {
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-26T18:00:00Z")?.timestamp() as f64;
    let lib = std::env::var("CSPICE_LIBRARY")?;
    let s = Spice::new(&lib, &root.join("kernels"), "de442s.bsp")?;
    let mut frames = vec![];
    let mut mids = vec![];
    let mut velocity = vec![];
    for b in 0..3 {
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
    for b in 0..3 {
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
                    .delay(p)
                })
                .collect::<Vec<_>>());
            for x in [-0.83, -0.37, 0.13, 0.69, 0.94] {
                let utc = start + (b as f64 + 0.5) * 600. + 300. * x;
                let et = s.et(utc)?;
                let mut tau = 2.4f64;
                for _ in 0..5 {
                    tau = s.surface(et + tau.rem_euclid(0.063), p)?;
                }
                max_phase =
                    max_phase.max((eval(&cf, x) - tau).abs() * std::f64::consts::TAU * 440e6);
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
        let mut ts = vec![];
        let mut near = vec![];
        let mut fd = vec![];
        for i in 0..=360 {
            let utc = start + i as f64 * 5.;
            let et = s.et(utc)?;
            ts.push(utc);
            near.push(s.echo(et, 1)?);
            fd.push(-440e6 * (s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?));
        }
        save_vec(&h, "prediction_utc_s", &ts)?;
        save_vec(&h, "near_delay_s", &near)?;
        save_vec(&h, "doppler_hz", &fd)?;
        println!("Geometry max phase error {max_phase:.6} rad");
    }
    Ok(())
}
fn main() -> Result<()> {
    if std::env::args().any(|v| v == "--geometry-only") {
        return geometry(Path::new(&std::env::args().nth(1).unwrap()));
    }
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    if let Err(e) = run(Path::new(&a[1]), &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1);
    }
    w.barrier();
    Ok(())
}
