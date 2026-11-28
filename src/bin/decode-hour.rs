use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, deconvolution::Inverse, resample::Sinc, *};
use mpi::traits::*;
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let result = run(
        Path::new(&a[1]),
        w.rank() as usize,
        w.size() as usize,
        a.get(2).map(String::as_str).unwrap_or(""),
    );
    if let Err(e) = result {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1)
    }
    w.barrier();
    if w.rank() == 0 {
        println!("All {} complex echo shards complete", w.size())
    }
    Ok(())
}
fn run(p: &Path, rank: usize, size: usize, mode: &str) -> Result<()> {
    ensure!(
        ["", "--full-20m", "--full-hour"].contains(&mode),
        "unsupported decoding mode"
    );
    let full = mode.starts_with("--full-");
    let hourly = mode == "--full-hour";
    let dir = p.join(if hourly {
        "full-hour"
    } else if full {
        "full-20m"
    } else {
        "focused-hour"
    });
    std::fs::create_dir_all(&dir)?;
    let g = hdf5::File::open(p.join("focused-hour/geometry.h5"))?;
    let extent = read_vec(&g, "utc_extent_s")?;
    let cc = read_vec(&g, "centre_delay_coefficients")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let selection = if full && !hourly {
        vec![mid - 600., mid + 600.]
    } else {
        extent.clone()
    };
    let phase0 = eval(&cc, 0.);
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let dr = LIGHT / (2. * 8e6);
    let r0 = if full { -1800. } else { -320. };
    let width = if full { 1900. } else { 370. };
    let nr = (width / dr).ceil() as usize + 1;
    let coarse_nr = 3801;
    let mut coarse: Vec<f32> = vec![];
    let mut voltage: Vec<f32> = vec![];
    let (mut times, mut front, mut delay, mut doppler) = (vec![], vec![], vec![], vec![]);
    let mut decoder = None;
    let sinc = Sinc::new();
    let mut epoch = None;
    for entry in inv {
        if entry.last.utc < selection[0] || entry.first.utc > selection[1] {
            continue;
        }
        let mut f = File::open(&entry.path)?;
        let off = if entry.first.utc < selection[0] {
            locate(&mut f, selection[0])?
        } else {
            0
        };
        f.seek(SeekFrom::Start(off))?;
        while let Some((h, data)) = next_header(&mut f)? {
            f.seek(SeekFrom::Start(data + 8 * h.ns as u64))?;
            if h.utc < selection[0] {
                continue;
            }
            if h.utc >= selection[1] {
                break;
            }
            ensure!(
                h.wave == 0
                    && h.freq == 440e6
                    && h.ipp_us == 62000.
                    && h.bw == 1
                    && h.fs == 4e6
                    && h.pulse_us == 2000.,
                "unsupported pulse in selected hour"
            );
            let epoch = *epoch.get_or_insert(h.utc);
            let index = ((h.utc - epoch) / 0.062).round() as usize;
            if index % size != rank {
                continue;
            }
            f.seek(SeekFrom::Start(data))?;
            let mut x = read_iq(&mut f, &h)?;
            let q = (h.utc - mid) / 1800.;
            let centre = eval(&cc, q);
            let fd = -440e6 * (eval(&cc, q + 0.5 / 1800.) - eval(&cc, q - 0.5 / 1800.));
            for (i, v) in x.iter_mut().enumerate() {
                *v *= C::from_polar(
                    1.,
                    -2. * std::f64::consts::PI * fd * (h.front_us * 1e-6 + i as f64 / h.fs),
                );
            }
            if decoder.is_none() {
                decoder = Some(Inverse::new(&h)?)
            }
            let dec = decoder.as_ref().unwrap();
            let y = dec.apply(&x)?;
            let order = (centre / 0.062).floor();
            let phase = C::from_polar(1., 2. * std::f64::consts::PI * 440e6 * (centre - phase0));
            for j in 0..nr {
                let relative = (r0 + j as f64 * dr) * 2. / LIGHT;
                let sample = (centre + relative - order * 0.062 - h.front_us * 1e-6) * 8e6;
                let supported =
                    sample > 64. && sample < (h.ns as f64 - h.pulse_us * 1e-6 * h.fs) * 2. - 64.;
                ensure!(
                    full || supported,
                    "limb strip outside complete pulse support"
                );
                let v = if supported {
                    sinc.at(&y, sample) * phase
                } else {
                    C::new(f64::NAN, f64::NAN)
                };
                voltage.extend([v.re as f32, v.im as f32]);
            }
            if full {
                let (yc, fc) = dec.apply_coarse(&x)?;
                for j in 0..coarse_nr {
                    let relative = (-1800. + j as f64 * 0.5) * 2. / LIGHT;
                    let sample = (centre + relative - order * 0.062 - h.front_us * 1e-6) * fc;
                    let v = if sample >= 32.
                        && sample < (h.ns as f64 - h.pulse_us * 1e-6 * h.fs) / h.fs * fc - 32.
                    {
                        sinc.at(&yc, sample) * phase
                    } else {
                        C::new(f64::NAN, f64::NAN)
                    };
                    coarse.extend([v.re as f32, v.im as f32]);
                }
            }
            times.push(h.utc);
            front.push(h.front_us);
            delay.push(centre);
            doppler.push(fd);
        }
    }
    ensure!(
        times.len() > if full { 120 } else { 400 },
        "insufficient pulse support in shard"
    );
    let path = dir.join(format!("echoes-{rank:03}.h5"));
    let tmp = dir.join(format!("echoes-{rank:03}.tmp.h5"));
    let h = hdf5::File::create(&tmp)?;
    h.new_dataset::<f32>()
        .shape((times.len(), nr, 2))
        .chunk((1, nr, 2))
        .create("voltage_re_im")?
        .write_raw(&voltage)?;
    if full {
        h.new_dataset::<f32>()
            .shape((times.len(), coarse_nr, 2))
            .chunk((1, coarse_nr, 2))
            .create("coarse_re_im")?
            .write_raw(&coarse)?;
        save_vec(
            &h,
            "coarse_relative_range_grid_km",
            &[-1800., 0.5, coarse_nr as f64],
        )?;
        text(&h,"coarse_response","149896.229 Hz total bandwidth, 10 percent cosine edge taper; 1 km nominal resolution, 0.5 km sample grid; NaN means incomplete receive support")?;
    }
    for (k, v) in [
        ("selection_utc_extent_s", selection),
        ("utc_s", times),
        ("gate_front_us", front),
        ("centre_delay_s", delay),
        ("removed_doppler_hz", doppler),
        ("relative_range_grid_km", vec![r0, dr, nr as f64]),
    ] {
        save_vec(&h, k, &v)?;
    }
    let dec = decoder.unwrap();
    save_vec(&h, "inverse_filter_response", &dec.response)?;
    save_vec(&h, "regularization", &[dec.regularization, 0.01])?;
    save_vec(&h, "bulk_phase_reference_delay_s", &[phase0])?;
    text(&h,"schema","moon.complex_echoes.v1; rows owned by UTC pulse index modulo MPI rank count; signed complex float32; relative one-way slant range from Moon centre")?;
    text(&h,"deconvolution","Tikhonov conjugate(S)/(abs(S)^2+0.01*median(abs(S)^2)); 10-percent cosine spectral edge taper; native 4 MHz signal bandwidth, output samples at 8 MHz; nominal delay resolution about 40 m; 18.737 m output sample spacing is oversampling, not resolution")?;
    text(&h,"phase","Positive approaching Doppler mixed out before inversion. Bulk carrier phase +2pi*440MHz*(centre_delay(t)-centre_delay(mid)) applied. Focus by interpolating at point-centre delay and multiplying +2pi*440MHz*(point-centre differential delay(t)-that value at mid).")?;
    text(&h, "processing", include_str!("decode-hour.rs"))?;
    text(
        &h,
        "inverse_implementation",
        include_str!("../deconvolution.rs"),
    )?;
    drop(h);
    std::fs::rename(tmp, path)?;
    println!(
        "rank {rank}: {} MB complex voltage",
        voltage.len() * 4 / 1000000
    );
    Ok(())
}
