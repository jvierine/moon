use anyhow::{ensure, Result};
use lunar_sar::{cheby::eval, resample::Sinc, *};
use mpi::traits::*;
use ndarray::s;
use num_complex::{Complex32, Complex64};
use std::path::Path;

fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let args: Vec<_> = std::env::args().collect();
    for frame in (world.rank() as usize..48).step_by(world.size() as usize) {
        if let Err(e) = map(
            Path::new(&args[1]),
            Path::new(&args[2]),
            frame / 2,
            frame % 2,
        ) {
            eprintln!("Frame {frame}: {e:#}");
            world.abort(1);
        }
    }
    Ok(())
}

fn map(root: &Path, law: &Path, frame: usize, hemisphere: usize) -> Result<()> {
    let g = hdf5::File::open(root.join("geometry-rust.h5"))?;
    let times = read_vec(&g, "utc_s")?;
    let near = read_vec(&g, "near_delay_s")?;
    let centre = read_vec(&g, "center_delay_s")?;
    let nodes = read_vec(&hdf5::File::open(law)?, "parameters")?;
    ensure!(nodes.len() == 90, "unexpected scattering law");
    let reference = scatter::law(45., &nodes);
    let inventory: Vec<Entry> =
        serde_json::from_slice(&std::fs::read(root.join("inventory-rust.json"))?)?;
    let mut pointing: Vec<(f64, f64)> = inventory
        .iter()
        .flat_map(|e| [(e.first.utc, e.first.el), (e.last.utc, e.last.el)])
        .collect();
    pointing.sort_by(|a, b| a.0.total_cmp(&b.0));
    pointing.dedup_by(|a, b| a.0 == b.0);
    let mut scan_amplitude = vec![0.; (600f64 / 0.062).ceil() as usize];

    let gains: Vec<_> = (0..=9000)
        .map(|i| (reference / scatter::law((i as f64 / 100.).clamp(3., 90.), &nodes)).sqrt())
        .collect();
    let interp = |ys: &[f64], t: f64| {
        let k = times
            .partition_point(|x| *x <= t)
            .saturating_sub(2)
            .min(times.len() - 4);
        (0..4)
            .map(|i| {
                ys[k + i]
                    * (0..4)
                        .filter(|j| *j != i)
                        .map(|j| (t - times[k + j]) / (times[k + i] - times[k + j]))
                        .product::<f64>()
            })
            .sum::<f64>()
    };
    let first = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?
        .timestamp_micros() as f64
        * 1e-6;
    let start = first + 600. * frame as f64;
    let fs = 4e6;
    let ipp = 0.062;
    let nt = (600f64 / ipp).ceil() as usize;
    let nr = 2351;
    let dx = LIGHT / (2. * fs);
    let native = (nr as f64 / dx).floor() as usize;
    let mut cube = vec![Complex32::default(); native * nt];
    let mut coverage = vec![0u32; native];
    let mut present = vec![false; nt];
    let sinc = Sinc::new();
    let mid = start + 300.;
    let ref_delay = interp(&centre, mid);
    let geometry = hdf5::File::open(root.join("sector-geometry--0.4.h5"))?;
    let all = read_vec(&geometry, "point_delay_coefficients")?;
    let cf = &all[(frame * 2 + hemisphere) * 13..(frame * 2 + hemisphere + 1) * 13];
    let focal_mid = eval(cf, 0.);
    let slope = (eval(cf, 1. / 300.) - eval(cf, -1. / 300.)) / 2.
        - (interp(&centre, mid + 1.) - interp(&centre, mid - 1.)) / 2.;
    let focus_doppler = -440e6 * slope;

    let mut epoch = f64::INFINITY;
    for shard in 0..128 {
        let h =
            hdf5::File::open(root.join(format!("experiment-1652-2100/echoes/rank-{shard:03}.h5")))?;
        let t = read_vec(&h, "utc_s")?;
        if let Some(t) = t.into_iter().find(|q| *q >= start - 0.0001) {
            epoch = epoch.min(t);
        }
    }
    ensure!(epoch < start + 1., "missing window start");
    for shard in 0..128 {
        let h =
            hdf5::File::open(root.join(format!("experiment-1652-2100/echoes/rank-{shard:03}.h5")))?;
        let t = read_vec(&h, "utc_s")?;
        let gate = read_vec(&h, "gate_start_s")?;
        let doppler = read_vec(&h, "removed_doppler_hz")?;
        let lo = t.partition_point(|q| *q < start - 0.0001);
        let hi = t.partition_point(|q| *q < start + 600. - 0.0001);
        if lo >= hi {
            continue;
        }
        let ds = h.dataset("complex_echo")?;
        let iq = ds.read_slice::<f32, _, ndarray::Ix3>(s![lo..hi, .., ..])?;
        let ns = ds.shape()[1];
        for j in lo..hi {
            let i = ((t[j] - epoch) / ipp).round() as usize;
            ensure!(
                i < nt && !present[i] && (t[j] - epoch - i as f64 * ipp).abs() < 0.001,
                "pulse grid mismatch at {}",
                t[j]
            );
            present[i] = true;
            let k = pointing
                .partition_point(|q| q.0 <= t[j])
                .saturating_sub(1)
                .min(pointing.len() - 2);
            let fraction =
                ((t[j] - pointing[k].0) / (pointing[k + 1].0 - pointing[k].0)).clamp(0., 1.);
            let elevation =
                (pointing[k].1 + fraction * (pointing[k + 1].1 - pointing[k].1)).to_radians();
            ensure!(elevation.sin() > 0., "nonvisible elevation");
            scan_amplitude[i] = elevation.sin().powf(-2.74 / 2.);

            let row = iq.slice(s![j - lo, .., ..]);
            let volt: Vec<_> = row
                .as_slice()
                .unwrap()
                .chunks_exact(2)
                .map(|v| Complex64::new(v[0] as f64, v[1] as f64))
                .collect();
            let lead = interp(&near, t[j]);
            let center = interp(&centre, t[j]);
            let focal = eval(cf, (t[j] - mid) / 300.);
            let migration = focal - lead - (focal_mid - interp(&near, mid));
            let phase_correction =
                440e6 * (focal - center - (focal_mid - ref_delay) - slope * (t[j] - mid));
            for k in 0..native {
                let range = -100.5 + (k as f64 + 0.5) * dx;
                let delay = (lead + 2. * range / LIGHT + migration).rem_euclid(ipp);
                let sample = (delay - gate[j]) * fs;
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let d = center * LIGHT / 2.;
                let r = lead * LIGHT / 2. + range;
                let mu = ((d - r) * (d + r) - 1737.4f64.powi(2)) / (2. * 1737.4 * r);
                let x = mu.clamp(0., 1.).acos().to_degrees() * 100.;
                let n = (x.floor() as usize).min(8999);
                let gain = gains[n] + (x - n as f64) * (gains[n + 1] - gains[n]);
                let phase = std::f64::consts::TAU
                    * (440e6 * (center - ref_delay) + doppler[j] * delay + phase_correction);
                let z =
                    sinc.at(&volt, sample) * Complex64::from_polar(gain * scan_amplitude[i], phase);
                cube[k * nt + i] = Complex32::new(z.re as f32, z.im as f32);
                coverage[k] += 1;
            }
        }
    }
    let count = present.iter().filter(|p| **p).count();
    ensure!(count > 9000, "only {count} pulses");
    let weights: Vec<_> = (0..nt)
        .map(|i| (0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / (nt - 1) as f64).cos()) as f32)
        .collect();
    let norm: f64 = weights
        .iter()
        .zip(&present)
        .filter(|(_, p)| **p)
        .map(|(w, _)| (*w as f64).powi(2))
        .sum();
    let df = 1. / (nt as f64 * ipp);
    let group = (0.005 / df).round() as usize;
    let nf = nt / group;
    let fft = rustfft::FftPlanner::<f32>::new().plan_fft_forward(nt);
    let mut scratch = vec![Complex32::default(); fft.get_inplace_scratch_len()];
    let mut power = vec![0.; nr * nf];
    let mut looks = vec![0u32; nr];
    for (k, row) in cube.chunks_exact_mut(nt).enumerate() {
        if coverage[k] != count as u32 {
            continue;
        }
        for (z, w) in row.iter_mut().zip(&weights) {
            *z *= *w;
        }
        fft.process_with_scratch(row, &mut scratch);
        let b = ((k as f64 + 0.5) * dx).floor() as usize;
        looks[b] += 1;
        for j in 0..nf {
            power[b * nf + j] += (0..group)
                .map(|m| f64::from(row[(j * group + m + nt.div_ceil(2)) % nt].norm_sqr()))
                .sum::<f64>()
                / (group as f64 * norm);
        }
    }
    for (b, row) in power.chunks_exact_mut(nf).enumerate() {
        for v in row {
            *v = if looks[b] > 0 {
                *v / looks[b] as f64
            } else {
                f64::NAN
            };
        }
    }
    let dir = root.join(format!(
        "sector-focused-inner-{}",
        if hemisphere == 0 { "north" } else { "south" }
    ));
    std::fs::create_dir_all(&dir)?;
    let h = hdf5::File::create(dir.join(format!("map-{frame:03}.h5")))?;
    h.new_dataset::<f64>()
        .shape((nr, nf))
        .deflate(4)
        .create("power")?
        .write_raw(&power)?;
    save_vec(
        &h,
        "doppler_hz",
        &(0..nf)
            .map(|j| (j as f64 * group as f64 + (group - 1) as f64 / 2. - (nt / 2) as f64) * df)
            .collect::<Vec<_>>(),
    )?;
    save_vec(
        &h,
        "range_from_predicted_leading_edge_km",
        &(0..nr).map(|i| i as f64 - 100.).collect::<Vec<_>>(),
    )?;
    save_vec(
        &h,
        "utc_extent_s",
        &[
            epoch,
            epoch + present.iter().rposition(|v| *v).unwrap() as f64 * ipp,
        ],
    )?;
    save_vec(
        &h,
        "native_range_samples_per_display_bin",
        &looks.iter().map(|v| *v as f64).collect::<Vec<_>>(),
    )?;
    text(&h,"processing","Native 4 MHz inverse-filtered complex echoes; fractional delay alignment, predicted bulk phase and scattering-law amplitude normalization before native-range Doppler FFT. Linear power averaged into 1 km by ~0.02 Hz display bins.")?;
    let scan_noise_gain = weights
        .iter()
        .zip(&scan_amplitude)
        .map(|(w, g)| (*w as f64 * g).powi(2))
        .sum::<f64>()
        / norm;
    save_vec(
        &h,
        "off_moon_power_gain",
        &[gains[9000].powi(2) * scan_noise_gain],
    )?;
    save_vec(&h, "scan_amplitude_gain", &scan_amplitude)?;
    text(&h,"scan_gain","Assumed total observed power factor sin(elevation)^2.74, applied once as complex-voltage multiplier sin(elevation)^-1.37 relative to zenith. This term includes net scan dependence. Directional beam illumination requires a separate normalized beam model and a scattering-law refit.")?;

    save_vec(&h, "focused_sector", &[focus_doppler, 1000., 300., 0.5])?;
    println!("Frame {frame}: {count} pulses, {native} native delay bins");
    Ok(())
}
