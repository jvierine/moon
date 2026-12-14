#[path = "../sector_layout.rs"]
mod sector_layout;
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    resample::Sinc,
    *,
};
use mpi::traits::*;
use ndarray::s;
use num_complex::{Complex32, Complex64};
use std::path::Path;

fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let args: Vec<_> = std::env::args().collect();
    let centers = sector_layout::centers()?;
    let stride = 2 * centers.len();
    let only_window = std::env::var("LUNAR_ONLY_WINDOW")
        .ok()
        .map(|x| x.parse::<usize>())
        .transpose()?;
    let only_sector = std::env::var("LUNAR_ONLY_SECTOR")
        .ok()
        .map(|x| x.parse::<usize>())
        .transpose()?;
    ensure!(
        only_window.is_none_or(|i| i < 24) && only_sector.is_none_or(|i| i < centers.len()),
        "invalid pilot selection"
    );
    let tasks: Vec<_> = (0..24 * stride)
        .filter(|&task| {
            only_window.is_none_or(|i| i == task / stride)
                && only_sector.is_none_or(|i| i == (task / 2) % centers.len())
        })
        .collect();
    for &frame in tasks
        .iter()
        .skip(world.rank() as usize)
        .step_by(world.size() as usize)
    {
        if let Err(e) = map(
            Path::new(&args[1]),
            Path::new(&args[2]),
            frame / stride,
            frame % 2,
            (frame / 2) % centers.len(),
            centers[(frame / 2) % centers.len()],
        ) {
            eprintln!("Frame {frame}: {e:#}");
            world.abort(1);
        }
    }
    Ok(())
}

fn map(
    root: &Path,
    law: &Path,
    frame: usize,
    hemisphere: usize,
    sector: usize,
    fraction: f64,
) -> Result<()> {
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
    let mut noise_weights = vec![0f64; native];
    let mut present = vec![false; nt];
    let sinc = Sinc::new();
    let mid = start + 300.;
    let ref_delay = interp(&centre, mid);

    let geometry = hdf5::File::open(root.join("sector-states.h5"))?;
    let all = read_vec(&geometry, "frames")?;
    let states: Vec<states::Frame> = all[frame * 13 * 36..(frame + 1) * 13 * 36]
        .chunks_exact(36)
        .map(|v| states::Frame {
            data: v.try_into().unwrap(),
        })
        .collect();
    let middle = read_vec(&geometry, "mid_frames")?;
    let fm = states::Frame {
        data: middle[frame * 36..(frame + 1) * 36].try_into().unwrap(),
    };
    let view = fm.view();
    let norm = |v: [f64; 3]| v.iter().map(|v| v * v).sum::<f64>().sqrt();
    let unit = |v: [f64; 3]| v.map(|x| x / norm(v));
    let distance = norm(view);
    let u = unit(view);
    let velocity = read_vec(&geometry, "view_velocity")?;
    let e = unit(velocity[frame * 3..frame * 3 + 3].try_into().unwrap());
    let mut n = [
        u[1] * e[2] - u[2] * e[1],
        u[2] * e[0] - u[0] * e[2],
        u[0] * e[1] - u[1] * e[0],
    ];
    if n[2] < 0. {
        n = n.map(|v| -v);
    }
    let n = unit(n);
    let sign = if hemisphere == 0 { 1. } else { -1. };
    let limb = (distance * distance - 1737.4f64.powi(2)).sqrt();
    let mut coefficients = Vec::with_capacity(native * 13);
    let mut midpoint = Vec::with_capacity(native);
    let mut slopes = Vec::with_capacity(native);
    let mut extent = Vec::with_capacity(native);
    let center_slope = (interp(&centre, mid + 1.) - interp(&centre, mid - 1.)) / 2.;
    for k in 0..native {
        let range = -100.5 + (k as f64 + 0.5) * dx;
        let r = (distance - 1737.4 + range).clamp(distance - 1737.4, limb);
        let mu = (((distance - r) * (distance + r) + 1737.4f64.powi(2)) / (2. * distance * 1737.4))
            .clamp(-1., 1.);
        let v = [0, 1, 2].map(|j| {
            1737.4
                * (u[j] * mu
                    + (e[j] * fraction + n[j] * sign * (1. - fraction * fraction).sqrt())
                        * (1. - mu * mu).sqrt())
        });
        extent.push(
            2. * 440e6 / LIGHT * distance * 1737.4 / r
                * norm(velocity[frame * 3..frame * 3 + 3].try_into().unwrap())
                * (1. - mu * mu).sqrt(),
        );
        let cf = fit(&states.iter().map(|f| f.delay(v)).collect::<Vec<_>>());
        midpoint.push(eval(&cf, 0.));
        slopes.push((eval(&cf, 1. / 300.) - eval(&cf, -1. / 300.)) / 2. - center_slope);
        coefficients.extend(cf);
    }
    let focus_doppler = -440e6 * slopes[((1100.5 / dx).floor() as usize).min(native - 1)];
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
            for k in 0..native {
                let cf = &coefficients[k * 13..(k + 1) * 13];
                let focal = eval(cf, (t[j] - mid) / 300.);
                let focal_mid = midpoint[k];
                let migration = focal - lead - (focal_mid - interp(&near, mid));
                let phase_correction =
                    440e6 * (focal - center - (focal_mid - ref_delay) - slopes[k] * (t[j] - mid));
                let range = -100.5 + (k as f64 + 0.5) * dx;
                let delay = (lead + 2. * range / LIGHT + migration).rem_euclid(ipp);
                let sample = (delay - gate[j]) * fs;
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let d = center * LIGHT / 2.;
                let r = lead * LIGHT / 2. + range + migration * LIGHT / 2.;
                let mu = ((d - r) * (d + r) - 1737.4f64.powi(2)) / (2. * 1737.4 * r);
                let x = mu.clamp(0., 1.).acos().to_degrees() * 100.;
                let n = (x.floor() as usize).min(8999);
                let gain = gains[n] + (x - n as f64) * (gains[n + 1] - gains[n]);
                let phase = std::f64::consts::TAU
                    * (440e6 * (center - ref_delay) + doppler[j] * delay + phase_correction);
                let z =
                    sinc.at(&volt, sample) * Complex64::from_polar(gain * scan_amplitude[i], phase);
                cube[k * nt + i] = Complex32::new(z.re as f32, z.im as f32);
                let window = 0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / (nt - 1) as f64).cos();
                noise_weights[k] += (window * gain * scan_amplitude[i]).powi(2);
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
    let mut range_noise_gain = vec![0.; nr];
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
        range_noise_gain[b] += noise_weights[k] / norm;
        for j in 0..nf {
            power[b * nf + j] += (0..group)
                .map(|m| f64::from(row[(j * group + m + nt.div_ceil(2)) % nt].norm_sqr()))
                .sum::<f64>()
                / (group as f64 * norm);
        }
    }
    for b in 0..nr {
        range_noise_gain[b] = if looks[b] > 0 {
            range_noise_gain[b] / looks[b] as f64
        } else {
            f64::NAN
        };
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
        "sector-all-{sector:02}-{}",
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

    save_vec(&h, "focus_normalized_doppler", &[fraction])?;
    save_vec(
        &h,
        "focus_delay_reference",
        &[interp(&near, mid), center_slope],
    )?;
    save_vec(&h, "focused_sector", &[focus_doppler, 1000., 300., 0.5])?;
    save_vec(
        &h,
        "focus_doppler_by_range",
        &(0..nr)
            .map(|j| -440e6 * slopes[(((j as f64 + 0.5) / dx).floor() as usize).min(native - 1)])
            .collect::<Vec<_>>(),
    )?;
    save_vec(
        &h,
        "half_doppler_span_by_range",
        &(0..nr)
            .map(|j| extent[(((j as f64 + 0.5) / dx).floor() as usize).min(native - 1)])
            .collect::<Vec<_>>(),
    )?;
    save_vec(&h, "noise_power_gain_by_range", &range_noise_gain)?;
    println!("Sector {sector}, hemisphere {hemisphere}, frame {frame}: {count} pulses, {native} native delay bins");
    Ok(())
}

mod states {
    use anyhow::Result;
    use lunar_sar::{cheby::*, *};
    use std::path::Path;
    type V = [f64; 3];
    fn add(a: V, b: V) -> V {
        [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    }
    fn sub(a: V, b: V) -> V {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }
    fn mul(a: V, b: f64) -> V {
        a.map(|x| x * b)
    }
    fn norm(a: V) -> f64 {
        dot(a, a).sqrt()
    }
    #[derive(Clone)]
    pub struct Frame {
        pub data: [f64; 36],
    }
    fn dot(a: V, b: V) -> f64 {
        a.iter().zip(b).map(|(x, y)| x * y).sum()
    }
    impl Frame {
        fn v(&self, k: usize) -> V {
            self.data[k..k + 3].try_into().unwrap()
        }
        fn rotate(&self, x: V, delta: f64) -> V {
            let mut y = [0.; 3];
            for i in 0..3 {
                for j in 0..3 {
                    y[i] += (self.data[12 + i * 3 + j] + self.data[21 + i * 3 + j] * delta) * x[j];
                }
            }
            y
        }
        pub fn delay(&self, x: V) -> f64 {
            let mut q = 0.02;
            let mut tau = 2.38;
            for _ in 0..4 {
                let rx = add(self.v(0), mul(self.v(3), q));
                let mut down = tau / 2.;
                let mut target = [0.; 3];
                for _ in 0..5 {
                    let delta = q + 1.2 - down;
                    target = add(add(self.v(6), mul(self.v(9), delta)), self.rotate(x, delta));
                    down = norm(sub(rx, target)) / crate::LIGHT;
                }
                let mut up = down;
                for _ in 0..5 {
                    let delta = q + 2.4 - down - up;
                    let tx = add(self.v(30), mul(self.v(33), delta));
                    up = norm(sub(tx, target)) / crate::LIGHT;
                }
                tau = down + up;
                q = tau.rem_euclid(0.062);
            }
            tau
        }
        pub fn view(&self) -> V {
            let v = sub(self.v(0), self.v(6));
            let mut body = [0.; 3];
            for j in 0..3 {
                for i in 0..3 {
                    body[j] += self.data[12 + i * 3 + j] * v[i];
                }
            }
            body
        }
        pub fn incidence_cos(&self, x: V) -> f64 {
            let v = self.view();
            let r = sub(v, x);
            dot(x, r) / (norm(x) * norm(r))
        }
    }
}
