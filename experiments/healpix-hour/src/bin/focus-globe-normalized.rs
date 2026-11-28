// Deterministic surface backprojection, from reusable complex echoes only.
// No data coherence estimates, autofocus, or phase diagnostics are computed.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::eval, resample::Sinc, *};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn main() -> Result<()> {
    let universe = mpi::initialize().unwrap();
    let world = universe.world();
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    if let Err(e) = run(p, &world) {
        eprintln!("rank {}: {e:#}", world.rank());
        world.abort(1)
    }
    world.barrier();
    Ok(())
}
fn run(p: &Path, world: &mpi::topology::SimpleCommunicator) -> Result<()> {
    let dir = p.join("focused-globe-o7");
    let geo = hdf5::File::open(dir.join("geometry.h5"))?;
    let pc = read_vec(&geo, "point_delay_coefficients")?;
    let cc = read_vec(&geo, "centre_delay_coefficients")?;
    let extent = read_vec(&geo, "utc_extent_s")?;
    let nh = cc.len();
    let np = pc.len() / nh;
    ensure!(np > 1000, "empty lunar grid");
    let start = extent[0];
    let mid = (extent[0] + extent[1]) / 2.;
    let h = hdf5::File::open(p.join(format!(
        "focused-hour-ruisdap-pilot/echoes/rank-{:03}.h5",
        world.rank()
    )))?;
    let times = read_vec(&h, "utc_s")?;
    let fronts = read_vec(&h, "gate_start_s")?;
    let fd = read_vec(&h, "removed_doppler_hz")?;
    let data = h.dataset("complex_echo")?.read_raw::<f32>()?;
    let ns = h.dataset("complex_echo")?.shape()[1];
    let fs = read_vec(&h, "sample_rate_hz")?[0];
    let frequency = read_vec(&h, "carrier_hz")?[0];
    let ipp = read_vec(&h, "ipp_s")?[0];
    let sinc = Sinc::new();
    let gl = hdf5::File::open(dir.join("amplitude-law.h5"))?;
    let vc = read_vec(&gl, "view_coefficients")?;
    let gain_table = read_vec(&gl, "amplitude_gain_mu")?;
    let xyz = read_vec(&geo, "surface_xyz_km")?;
    let mut noise_weights = vec![0.; 7 * np];

    let dc0 = eval(&cc, 0.);
    let dr0: Vec<_> = pc.chunks_exact(nh).map(|cf| eval(cf, 0.)).collect();
    let mut sums = vec![C::default(); 7 * np];
    let mut weights = vec![0.; 7 * np];
    let mut counts = vec![0u64; 7 * np];
    for (i, &t) in times.iter().enumerate() {
        let x = (t - mid) / 1800.;
        let block = ((t - start) / 600.).floor() as usize;
        ensure!(block < 6, "pulse outside hour");
        let wlong = 0.5 - 0.5 * (std::f64::consts::PI * 2. * (t - start) / 3600.).cos();
        let wshort = 0.5
            - 0.5 * (std::f64::consts::PI * 2. * ((t - start) - block as f64 * 600.) / 600.).cos();
        let view = [
            eval(&vc[0..13], x),
            eval(&vc[13..26], x),
            eval(&vc[26..39], x),
        ];
        let centre = eval(&cc, x);
        let common = C::from_polar(1., 2. * std::f64::consts::PI * frequency * (centre - dc0));
        let base = i * ns * 2;
        let row: Vec<C> = (0..ns)
            .map(|j| C::new(data[base + 2 * j] as f64, data[base + 2 * j + 1] as f64))
            .collect();
        for j in 0..np {
            let relative = eval(&pc[j * nh..(j + 1) * nh], x);
            let tau = centre + relative;
            let q = tau.rem_euclid(ipp);
            let sample = (q - fronts[i]) * fs;
            if sample < 32. || sample > ns as f64 - 33. {
                continue;
            }
            let echo = sinc.at(&row, sample);
            let phase = C::from_polar(
                1.,
                2. * std::f64::consts::PI * (frequency * (relative - dr0[j]) + fd[i] * q),
            );
            let v = &xyz[j * 3..j * 3 + 3];
            let rx = [view[0] - v[0], view[1] - v[1], view[2] - v[2]];
            let mu = (v[0] * rx[0] + v[1] * rx[1] + v[2] * rx[2])
                / (1737.4 * (rx[0] * rx[0] + rx[1] * rx[1] + rx[2] * rx[2]).sqrt());
            if mu <= 0. {
                continue;
            }
            let qg = mu.clamp(0., 1.) * 8192.;
            let ig = (qg.floor() as usize).min(8191);
            let frac = qg - ig as f64;
            let gain = gain_table[ig] * (1. - frac) + gain_table[ig + 1] * frac;
            let z = echo * common * phase * gain;

            for (map, w) in [(0, wlong), (block + 1, wshort)] {
                let k = map * np + j;
                sums[k] += z * w;
                weights[k] += w * w;
                noise_weights[k] += w * w * gain * gain;
                counts[k] += 1;
            }
        }
    }
    let mut summed = if world.rank() == 0 {
        vec![C::default(); sums.len()]
    } else {
        vec![]
    };
    let send = unsafe { std::slice::from_raw_parts(sums.as_ptr() as *const f64, sums.len() * 2) };
    if world.rank() == 0 {
        let recv = unsafe {
            std::slice::from_raw_parts_mut(summed.as_mut_ptr() as *mut f64, summed.len() * 2)
        };
        world
            .process_at_rank(0)
            .reduce_into_root(send, recv, SystemOperation::sum())
    } else {
        world
            .process_at_rank(0)
            .reduce_into(send, SystemOperation::sum())
    };
    let mut sw = vec![0.; weights.len()];
    world.all_reduce_into(&weights[..], &mut sw[..], SystemOperation::sum());
    let mut nw = vec![0.; noise_weights.len()];
    world.all_reduce_into(&noise_weights[..], &mut nw[..], SystemOperation::sum());
    let mut count = vec![0u64; counts.len()];
    world.all_reduce_into(&counts[..], &mut count[..], SystemOperation::sum());
    if world.rank() == 0 {
        let profile = hdf5::File::open(p.join("focused-hour-ruisdap-pilot/decoded-profile.h5"))?;
        let noise = read_vec(&profile, "noise_power")?[0];
        let noise_gain: Vec<_> = nw
            .iter()
            .zip(&sw)
            .map(|(n, w)| if *w > 0. { n / w } else { f64::NAN })
            .collect();
        let power: Vec<_> = summed
            .iter()
            .zip(&sw)
            .map(|(v, w)| if *w > 0. { v.norm_sqr() / w } else { f64::NAN })
            .collect();
        let out = hdf5::File::create(dir.join("focused-normalized.h5"))?;
        out.new_dataset::<u64>()
            .shape(np)
            .create("nested_index")?
            .write_raw(&geo.dataset("nested_index")?.read_raw::<u64>()?)?;
        out.new_dataset::<f64>()
            .shape((7, np))
            .create("focused_power")?
            .write_raw(&power)?;
        out.new_dataset::<u64>()
            .shape((7, np))
            .create("support_pulses")?
            .write_raw(&count)?;
        save_vec(&out, "noise_power", &[noise])?;
        save_vec(&out, "noise_gain", &noise_gain)?;
        text(&out,"amplitude_normalization","Each pulse multiplied by sqrt(S45/Sincidence) before phase summation. Power divided by unscaled sum Hann squared; noise_gain stores sum Hann squared gain squared / sum Hann squared. This is normalized power relative to reference noise, not improved detection SNR.")?;
        save_vec(&out, "utc_extent_s", &extent)?;
        for name in [
            "latitude_deg",
            "longitude_east_deg",
            "surface_xyz_km",
            "incidence_deg",
            "mid_view_unit",
            "healpix_order",
        ] {
            save_vec(&out, name, &read_vec(&geo, name)?)?;
        }
        text(&out,"mapping","Map 0: full hour; maps 1..6: successive ten-minute apertures, all separately phase-focused on the same fixed lunar surface points. Array axis 1: visible lunar HEALPix cell centres, ordered by stored NESTED indices. Predicted two-way delay and phase only; no autofocus or data coherence checks.")?;
        text(&out,"phase","At each candidate surface point solve receive time and fast-time alias, interpolate complex inverse-filtered voltage with 64-tap Kaiser-sinc, restore the recorded fast-time Doppler deramp, and apply positive two-way geometric carrier phase. Independent Hann windows per aperture; squared amplitude divided by sum of squared weights.")?;
        text(&out,"surface","1737.4 km sphere, no DEM. DE442 positions, DE440 lunar orientation. Surface positions use the lunar MOON_ME body frame, with east-positive longitude. Samples are point-focused values; cell area averaging is a separate step.")?;
        text(
            &out,
            "implementation",
            include_str!("focus-globe-normalized.rs"),
        )?;
        println!("Focused hour plus six ten-minute subapertures; {np} surface points; {} MPI ranks; no data coherence analysis",world.size());
    }
    Ok(())
}
