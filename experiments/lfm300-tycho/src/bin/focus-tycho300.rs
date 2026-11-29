//! Native-bandwidth backprojection with retained temporal looks, on interpolated LOLA radial
//! elevations (default, LOLA_DEM_DIR) or an explicitly requested 1737.4 km sphere (`--sphere`).
//!
//! focus-tycho300 ROOT (INDEX | count | --centre LON_DEG LAT_DEG) [--sphere]
//!     [--law SCATTERING_LAW_H5] [--out DIR] [--name NAME] [--step KM]
//! --step sets the point spacing of the 801x801 grid (default 0.25 km); each pixel is one
//! coherently focused point sample, so a coarser step does not integrate more surface.
//! The polar Fourier Jacobian uses RF wavenumber, not baseband offset.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    resample::Sinc,
    terrain::Terrain,
    *,
};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;
use std::path::Path;

#[path = "patch_support/frame300.rs"]
mod frame;
#[path = "patch_support/scatter.rs"]
mod scatter;
use frame::Frame;

const TILE: usize = 801;
const STEP: f64 = 0.25;
const R: f64 = 1737.4;
const FC: f64 = 440e6;
const FS: f64 = 400e3;
const IPP: f64 = 0.063;
const LOOKS: usize = 1;

struct Options {
    tile: usize,
    centre: Option<(f64, f64)>,
    sphere: bool,
    law: Option<std::path::PathBuf>,
    out: Option<std::path::PathBuf>,
    name: Option<String>,
    step: f64,
}
fn run(root: &Path, world: &mpi::topology::SimpleCommunicator, o: &Options) -> Result<()> {
    let tile = o.tile;
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-26T18:00:00Z")?.timestamp_micros()
        as f64
        * 1e-6;
    let geometry = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&geometry, "frames")?;
    ensure!(raw.len() == 3 * 13 * 36);
    let mids = read_vec(&geometry, "mid_frames")?;
    let views: Vec<_> = mids
        .chunks_exact(36)
        .map(|v| {
            Frame {
                data: v.try_into().unwrap(),
            }
            .view()
        })
        .collect();
    ensure!(views.len() == 3);
    let dot = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let unit = |a: [f64; 3]| {
        let d = dot(a, a).sqrt();
        a.map(|x| x / d)
    };
    let directions: Vec<_> = views.iter().map(|&v| unit(v)).collect();
    let mut patches = Vec::new();
    let bands = 68;
    let dy = std::f64::consts::PI / bands as f64;
    for band in 0..bands {
        let lat = -std::f64::consts::FRAC_PI_2 + (band as f64 + 0.5) * dy;
        let cols = (std::f64::consts::TAU * R * lat.cos() / 80.).ceil() as usize;
        for col in 0..cols {
            let lon = std::f64::consts::TAU * (col as f64 + 0.5) / cols as f64;
            let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
            if directions.iter().any(|&v| dot(v, up) > -0.055) {
                patches.push((lon, lat, up));
            }
        }
    }
    if tile == usize::MAX && o.centre.is_none() {
        if world.rank() == 0 {
            println!("{}", patches.len());
        }
        return Ok(());
    }
    let (lon, lat, up) = if let Some((lon_deg, lat_deg)) = o.centre {
        let (lon, lat) = (
            lon_deg.to_radians().rem_euclid(std::f64::consts::TAU),
            lat_deg.to_radians(),
        );
        (
            lon,
            lat,
            [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()],
        )
    } else {
        ensure!(tile < patches.len());
        patches[tile]
    };
    let east_basis = [-lon.sin(), lon.cos(), 0.];
    let north_basis = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
    let east: Vec<_> = (0..TILE)
        .map(|i| (i as f64 - (TILE / 2) as f64) * o.step)
        .collect();
    let north = east.clone();
    let points: Vec<_> = north
        .iter()
        .flat_map(|&y| {
            east.iter().map(move |&x| {
                let radius = x.hypot(y);
                let theta = radius / R;
                let scale = if radius > 0. {
                    R * theta.sin() / radius
                } else {
                    1.
                };
                [0, 1, 2].map(|k| {
                    R * theta.cos() * up[k] + scale * (x * east_basis[k] + y * north_basis[k])
                })
            })
        })
        .collect();
    // The sphere is an explicit model choice, never a silent fallback for a missing DEM.
    let (points, terrain_label, surface_model) = if o.sphere {
        (points, "none: 1737.4 km reference sphere".to_string(), "1737.4 km reference sphere in Moon_ME (DE440 ME421-aligned frame), zero terrain elevation")
    } else {
        let dem_dir = std::env::var_os("LOLA_DEM_DIR")
            .ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required unless --sphere is given"))?;
        let terrain = Terrain::open(Path::new(&dem_dir))?;
        (points.into_iter().map(|p| terrain.point(p)).collect(), terrain.label, "Bilinearly interpolated LOLA LDEM_64 radial surface in Moon_ME (DE440 ME421-aligned frame)")
    };
    let law_path = o
        .law
        .clone()
        .unwrap_or_else(|| root.join("scattering-law.h5"));
    let law_h = hdf5::File::open(&law_path)?;
    let law = read_vec(&law_h, "parameters")?;
    ensure!(law.len() == 90);
    let reference = scatter::law(45., &law);
    let gains: Vec<_> = (0..=9000)
        .map(|i| (reference / scatter::law(i as f64 / 100., &law)).sqrt())
        .collect();
    let inventory: Vec<Entry> =
        serde_json::from_slice(&std::fs::read(root.join("inventory-rust.json"))?)?;
    let mut pointing: Vec<_> = inventory
        .iter()
        .flat_map(|e| [(e.first.utc, e.first.el), (e.last.utc, e.last.el)])
        .collect();
    pointing.sort_by(|a, b| a.0.total_cmp(&b.0));
    pointing.dedup_by(|a, b| a.0 == b.0);
    ensure!(pointing.len() >= 2);
    let np = points.len();
    let mut incidence_coefficients = Vec::new();

    let mut coefficients = Vec::new();
    for (block, aperture) in raw.chunks_exact(13 * 36).enumerate() {
        let states: Vec<_> = aperture
            .chunks_exact(36)
            .map(|v| Frame {
                data: v.try_into().unwrap(),
            })
            .collect();
        let owner = block as i32 % world.size();
        let mut chunk = vec![0.; 13 * np];
        if world.rank() == owner {
            for (&p, cf) in points.iter().zip(chunk.chunks_exact_mut(13)) {
                cf.copy_from_slice(&fit(&states.iter().map(|f| f.delay(p)).collect::<Vec<_>>()));
            }
        }
        world.process_at_rank(owner).broadcast_into(&mut chunk[..]);
        coefficients.extend(chunk);
        let mut angles = vec![0.; 13 * np];
        if world.rank() == owner {
            for (&p, cf) in points.iter().zip(angles.chunks_exact_mut(13)) {
                cf.copy_from_slice(&fit(&states
                    .iter()
                    .map(|f| f.incidence_cos(p))
                    .collect::<Vec<_>>()));
            }
        }
        world.process_at_rank(owner).broadcast_into(&mut angles[..]);
        incidence_coefficients.extend(angles);
    }
    let mut sums = vec![0.; 2 * LOOKS * np];
    let mut normalized_sums = vec![0.; 2 * LOOKS * np];
    let mut noise_weights = vec![0.; LOOKS * np];
    let mut weights = vec![0.; LOOKS * np];
    let mut planner = FftPlanner::new();
    let sinc = Sinc::new();
    for shard in (world.rank() as usize..world.size() as usize).step_by(world.size() as usize) {
        let h = hdf5::File::open(root.join(format!("echoes/rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - FS).abs() < 1.);
        ensure!((read_vec(&h, "carrier_hz")?[0] - FC).abs() < 1.);
        let time = read_vec(&h, "utc_s")?;
        let gate = read_vec(&h, "gate_start_s")?;
        let fd = read_vec(&h, "removed_doppler_hz")?;
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1];
        let voltage = ds.read_raw::<f32>()?;
        let nf = (2 * ns).next_power_of_two();
        let forward = planner.plan_fft_forward(nf);
        let inverse = planner.plan_fft_inverse(nf);
        let mut row = vec![C::default(); nf];
        for (i, &utc) in time.iter().enumerate() {
            let t = utc - epoch;
            if !(0. ..1800.).contains(&t) {
                continue;
            }
            let pk = pointing
                .partition_point(|v| v.0 <= utc)
                .saturating_sub(1)
                .min(pointing.len() - 2);
            let fraction =
                ((utc - pointing[pk].0) / (pointing[pk + 1].0 - pointing[pk].0)).clamp(0., 1.);
            let el =
                (pointing[pk].1 + fraction * (pointing[pk + 1].1 - pointing[pk].1)).to_radians();
            ensure!(el.sin() > 0., "nonvisible station elevation");
            let scan_gain = el.sin().powf(-1.37);
            let block = (t / 600.) as usize;

            let latest = (t / 900.) as usize;
            let x = (t.rem_euclid(600.) - 300.) / 300.;
            row.fill(C::default());
            for (z, s) in row
                .iter_mut()
                .zip(voltage[i * ns * 2..(i + 1) * ns * 2].chunks_exact(2))
            {
                *z = C::new(s[0] as f64, s[1] as f64);
            }
            forward.process(&mut row);
            for (k, z) in row.iter_mut().enumerate() {
                let f = if k < nf / 2 {
                    k as f64
                } else {
                    k as f64 - nf as f64
                } * FS
                    / nf as f64;
                *z *= (1. + (f + fd[i]) / FC) / nf as f64;
            }
            inverse.process(&mut row);
            for j in 0..np {
                let start = (block * np + j) * 13;
                let mu = eval(&incidence_coefficients[start..start + 13], x);
                if mu <= 0. {
                    continue;
                }
                let start = (block * np + j) * 13;
                let tau = eval(&coefficients[start..start + 13], x);
                let delay = tau.rem_euclid(IPP);
                let sample = (delay - gate[i]) * FS;
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let phase =
                    std::f64::consts::TAU * (FC * (tau - 2.4) + fd[i] * delay).rem_euclid(1.);
                let angle = mu.clamp(0., 1.).acos().to_degrees() * 100.;
                let gi = (angle.floor() as usize).min(8999);
                let amp =
                    scan_gain * (gains[gi] + (angle - gi as f64) * (gains[gi + 1] - gains[gi]));
                let value = sinc.at(&row[..ns], sample) * C::from_polar(1., phase);
                for look in latest.saturating_sub(1)..=latest.min(LOOKS - 1) {
                    let age = t - look as f64 * 900.;
                    let w = 0.5 - 0.5 * (std::f64::consts::TAU * age / 1800.).cos();
                    let k = look * np + j;
                    sums[2 * k] += w * value.re;
                    sums[2 * k + 1] += w * value.im;
                    weights[k] += w * w;
                    normalized_sums[2 * k] += w * amp * value.re;
                    normalized_sums[2 * k + 1] += w * amp * value.im;
                    noise_weights[k] += (w * amp).powi(2);
                }
            }
        }
    }
    let mut total = vec![0.; sums.len()];
    let mut weight = vec![0.; weights.len()];
    world.all_reduce_into(&sums[..], &mut total[..], SystemOperation::sum());
    world.all_reduce_into(&weights[..], &mut weight[..], SystemOperation::sum());
    let mut normalized_total = vec![0.; sums.len()];
    let mut normalized_noise = vec![0.; weights.len()];
    world.all_reduce_into(
        &normalized_sums[..],
        &mut normalized_total[..],
        SystemOperation::sum(),
    );
    world.all_reduce_into(
        &noise_weights[..],
        &mut normalized_noise[..],
        SystemOperation::sum(),
    );
    if world.rank() == 0 {
        let power: Vec<_> = total
            .chunks_exact(2)
            .zip(&weight)
            .map(|(z, &w)| {
                if w > 0. {
                    (z[0] * z[0] + z[1] * z[1]) / w
                } else {
                    f64::NAN
                }
            })
            .collect();
        let pooled_side = (TILE - 1) / 2;
        let pool = |p: &[f64]| -> Vec<f64> {
            (0..pooled_side)
                .flat_map(|y| {
                    (0..pooled_side).map(move |x| {
                        let vals = [
                            p[(2 * y) * TILE + 2 * x],
                            p[(2 * y) * TILE + 2 * x + 1],
                            p[(2 * y + 1) * TILE + 2 * x],
                            p[(2 * y + 1) * TILE + 2 * x + 1],
                        ];
                        if vals.iter().all(|v| v.is_finite()) {
                            vals.iter().sum::<f64>() / 4.
                        } else {
                            f64::NAN
                        }
                    })
                })
                .collect()
        };
        let dir = o.out.clone().unwrap_or_else(|| {
            root.join(if o.sphere {
                "moon-sphere-patch-looks"
            } else {
                "moon-ldem-patch-looks"
            })
        });
        let stem = o.name.clone().unwrap_or_else(|| format!("tile-{tile:03}"));
        std::fs::create_dir_all(&dir)?;
        let temp = dir.join(format!("{stem}.tmp.h5"));
        let out = hdf5::File::create(&temp)?;
        out.new_dataset::<f64>()
            .shape((LOOKS, TILE, TILE))
            .create("look_power")?
            .write_raw(&power)?;
        let normalized_power: Vec<_> = normalized_total
            .chunks_exact(2)
            .zip(&weight)
            .map(|(z, &w)| {
                if w > 0. {
                    (z[0] * z[0] + z[1] * z[1]) / w
                } else {
                    f64::NAN
                }
            })
            .collect();
        out.new_dataset::<f64>()
            .shape((LOOKS, TILE, TILE))
            .create("normalized_look_power")?
            .write_raw(&normalized_power)?;
        save_vec(&out, "normalized_voltage_re_im", &normalized_total)?;
        save_vec(&out, "normalized_noise_weight_square", &normalized_noise)?;
        save_vec(
            &out,
            "incidence_cos_cheby_coefficients",
            &incidence_coefficients,
        )?;
        save_vec(&out, "scattering_law_parameters", &law)?;
        text(&out, "terrain_label", &terrain_label)?;
        text(&out, "surface_model", surface_model)?;
        text(&out, "scattering_law_source", &law_path.to_string_lossy())?;
        text(&out, "normalization", "Per pulse sqrt(S(45deg)/S(incidence)) times sin(elevation)^-1.37 applied to complex voltage. Net elevation power gain assumed sin(el)^2.74; independent directional Tx pattern unavailable. Radial incidence, no terrain facet normals or shadowing. Raw and normalized complex sums retained; noise weights propagated separately.")?;
        let pooled = pool(&power);
        let normalized_pooled = pool(&normalized_power);
        out.new_dataset::<f64>()
            .shape((1, pooled_side, pooled_side))
            .create("power_pooled_500m")?
            .write_raw(&pooled)?;
        out.new_dataset::<f64>()
            .shape((1, pooled_side, pooled_side))
            .create("normalized_power_pooled_500m")?
            .write_raw(&normalized_pooled)?;
        save_vec(
            &out,
            "pooled_east_km",
            &(0..pooled_side)
                .map(|i| (east[2 * i] + east[2 * i + 1]) * 0.5)
                .collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "pooled_north_km",
            &(0..pooled_side)
                .map(|i| (north[2 * i] + north[2 * i + 1]) * 0.5)
                .collect::<Vec<_>>(),
        )?;
        save_vec(&out, "east_km", &east)?;
        save_vec(&out, "north_km", &north)?;
        save_vec(
            &out,
            "centre_lon_lat_deg",
            &[lon.to_degrees(), lat.to_degrees()],
        )?;
        save_vec(
            &out,
            "utc_look_start_end_s",
            &(0..LOOKS)
                .flat_map(|i| {
                    let start = epoch + i as f64 * 900.;
                    [start, start + 1800.]
                })
                .collect::<Vec<_>>(),
        )?;
        text(&out,"processing",&format!("{surface_model}; CSPICE cached two-way delays evaluated separately per terrain pixel; full 300 kHz inverse-filtered echoes, 64-tap fractional delay, positive RF radial weighting and Hann aperture. One 30-minute look; no temporal averaging. {:.0} m point sampling is not a resolution claim and does not integrate power over the pixel. No angular Jacobian or terrain shadowing. Overlapping looks are correlated and must not be treated as independent measurements.", 1000. * o.step))?;
        save_vec(
            &out,
            "surface_xyz_km",
            &points.iter().flatten().copied().collect::<Vec<_>>(),
        )?;
        save_vec(&out, "delay_cheby_coefficients_s", &coefficients)?;
        save_vec(&out, "look_weight_square", &weight)?;
        save_vec(&out, "focused_voltage_re_im", &total)?;
        let velocities = read_vec(&geometry, "view_velocity")?;
        let mut conjugates = Vec::with_capacity(24 * np * 3);
        for (u, velocity) in directions.iter().zip(velocities.chunks_exact(3)) {
            let n = unit([
                u[1] * velocity[2] - u[2] * velocity[1],
                u[2] * velocity[0] - u[0] * velocity[2],
                u[0] * velocity[1] - u[1] * velocity[0],
            ]);
            for &p in &points {
                let d = dot(n, p);
                conjugates.extend([0, 1, 2].map(|k| (p[k] - 2. * d * n[k]) as f32));
            }
        }
        out.new_dataset::<f32>()
            .shape((3, np, 3))
            .deflate(3)
            .create("opposite_branch_candidate_xyz_km")?
            .write_raw(&conjugates)?;
        text(&out,"ambiguity","Candidate equal-range/equal-Doppler spherical mirror points per ten-minute midpoint. Kernel assembly must propagate neighborhoods of these points through the recorded pulse epochs, fractional range response and actual focus weights. Candidate coordinates are not response coefficients.")?;
        drop(out);

        std::fs::rename(temp, dir.join(format!("{stem}.h5")))?;
    }
    Ok(())
}
fn options() -> Result<Options> {
    let a: Vec<String> = std::env::args().skip(2).collect();
    let mut o = Options {
        tile: usize::MAX,
        centre: None,
        sphere: false,
        law: None,
        out: None,
        name: None,
        step: STEP,
    };
    let mut i = 0;
    let value = |i: usize| {
        a.get(i + 1)
            .cloned()
            .ok_or_else(|| anyhow::anyhow!("{} needs a value", a[i]))
    };
    while i < a.len() {
        match a[i].as_str() {
            "count" => {}
            "--sphere" => o.sphere = true,
            "--centre" => {
                let lon: f64 = value(i)?.parse()?;
                let lat: f64 = a
                    .get(i + 2)
                    .ok_or_else(|| anyhow::anyhow!("--centre LON LAT"))?
                    .parse()?;
                o.centre = Some((lon, lat));
                i += 2;
                i += 1;
                continue;
            }
            "--law" => {
                o.law = Some(value(i)?.into());
                i += 1;
            }
            "--out" => {
                o.out = Some(value(i)?.into());
                i += 1;
            }
            "--name" => {
                o.name = Some(value(i)?);
                i += 1;
            }
            "--step" => {
                o.step = value(i)?.parse()?;
                ensure!(o.step > 0. && o.step <= 20., "--step must be in (0, 20] km");
                i += 1;
            }
            v => {
                o.tile = v
                    .parse()
                    .map_err(|_| anyhow::anyhow!("unrecognised argument {v}"))?
            }
        }
        i += 1;
    }
    Ok(o)
}
fn main() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let root = std::env::args_os()
        .nth(1)
        .ok_or_else(|| anyhow::anyhow!("missing product root"))?;
    let o = match options() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("{e:#}");
            world.abort(2);
        }
    };
    if let Err(e) = run(Path::new(&root), &world, &o) {
        eprintln!("{e:#}");
        world.abort(1);
    }
    Ok(())
}
