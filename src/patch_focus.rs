//! Native-bandwidth backprojection with interpolated LOLA radial elevations and retained temporal looks.
//! The polar Fourier Jacobian uses RF wavenumber, not baseband offset.
use crate::{
    cheby::{eval, fit},
    resample::Sinc,
    terrain::Terrain,
    *,
};
use anyhow::{ensure, Result};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;
use std::path::Path;

#[path = "patch/frame.rs"]
pub mod frame;
#[path = "patch/angular_legacy.rs"]
mod scatter;
use frame::Frame;

const R: f64 = 1737.4;
#[derive(Clone)]
pub struct Config {
    pub epoch: f64,
    pub fs: f64,
    pub fc: f64,
    pub ipp: f64,
    pub looks: usize,
    pub blocks: usize,
    pub shards: usize,
    pub echo_dir: String,
    pub side: usize,
    pub step: f64,
    pub pool: usize,
    pub centre: Option<(f64, f64)>,
    pub output: Option<std::path::PathBuf>,
    pub name: Option<String>,
}
impl Config {
    pub fn four_mhz() -> Self {
        Self {
            epoch: chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")
                .expect("fixed valid UTC epoch")
                .timestamp_micros() as f64
                * 1e-6,
            fs: 4e6,
            fc: 440e6,
            ipp: 0.062,
            looks: 15,
            blocks: 24,
            shards: 128,
            echo_dir: "experiment-1652-2100/echoes".into(),
            side: 241,
            step: 0.5,
            pool: 1,
            centre: None,
            output: None,
            name: None,
        }
    }
    /// 30 November 2026: 16 MHz LFM at 430 MHz, 62.5 ms IPP, 20:23:52-00:53:52 UT (27 blocks).
    pub fn sixteen_mhz() -> Self {
        Self {
            epoch: 1796070232.306375,
            fs: 16e6,
            fc: 430e6,
            ipp: 0.0625,
            looks: 1,
            blocks: 27,
            shards: 64,
            echo_dir: "echoes".into(),
            side: 241,
            step: 0.5,
            pool: 1,
            centre: None,
            output: None,
            name: None,
        }
    }
    pub fn lfm300(shards: usize) -> Self {
        Self {
            epoch: 1795716000.,
            fs: 400e3,
            fc: 440e6,
            ipp: 0.063,
            looks: 1,
            blocks: 3,
            shards,
            echo_dir: "echoes".into(),
            side: 801,
            step: 0.25,
            pool: 4,
            centre: Some((-11.36, -43.31)),
            output: None,
            name: Some("tycho300".into()),
        }
    }
}
pub fn run(
    root: &Path,
    world: &mpi::topology::SimpleCommunicator,
    tile: usize,
    cfg: &Config,
) -> Result<()> {
    let (epoch, fs, fc, ipp, looks, tile_side, grid_step) = (
        cfg.epoch, cfg.fs, cfg.fc, cfg.ipp, cfg.looks, cfg.side, cfg.step,
    );
    let geometry = hdf5::File::open(root.join("sector-states.h5"))?;
    let raw = read_vec(&geometry, "frames")?;
    ensure!(raw.len() == cfg.blocks * 13 * 36);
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
    ensure!(views.len() == cfg.blocks);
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
    // Include named test sites after the regular overlapping atlas.
    for (lon_deg, lat_deg) in [(-11.36_f64, -43.31_f64), (-20.08, 9.62), (20.08, 43.73)] {
        let (lon, lat) = (lon_deg.to_radians(), lat_deg.to_radians());
        let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
        patches.push((lon, lat, up));
        if tile == usize::MAX && world.rank() == 0 {
            eprintln!("Test site {}: {lon_deg}, {lat_deg}", patches.len() - 1);
        }
    }
    if tile == usize::MAX && cfg.centre.is_none() {
        if world.rank() == 0 {
            println!("{}", patches.len());
        }
        return Ok(());
    }
    let (lon, lat, up) = if let Some((lon, lat)) = cfg.centre {
        let (lon, lat) = (lon.to_radians(), lat.to_radians());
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
    let pool_power = std::env::var_os("MOON_POOL_500M").is_some();
    let subtile = std::env::var("MOON_FULL_SUBTILE")
        .ok()
        .map(|value| value.parse::<usize>())
        .transpose()?;
    ensure!(
        subtile.is_none_or(|index| pool_power && index < 256),
        "invalid full-patch subtile"
    );
    let side = if subtile.is_some() { 210 } else { tile_side };
    let step = if pool_power { 0.5 / 14. } else { grid_step };
    let axis = |index: usize| -> Vec<f64> {
        (0..side)
            .map(|i| {
                if subtile.is_some() {
                    -60. + 7.5 * index as f64 + (i as f64 + 0.5) * step
                } else {
                    (i as f64 - (side / 2) as f64) * step
                }
            })
            .collect()
    };
    let east = axis(subtile.unwrap_or(0) % 16);
    let north = axis(subtile.unwrap_or(0) / 16);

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
    let dem_dir = std::env::var_os("LOLA_DEM_DIR")
        .ok_or_else(|| anyhow::anyhow!("LOLA_DEM_DIR is required; no spherical fallback"))?;
    let terrain = Terrain::open(Path::new(&dem_dir))?;
    let points: Vec<_> = points.into_iter().map(|p| terrain.point(p)).collect();
    let law_h = hdf5::File::open(root.join("scattering-law.h5"))?;
    let law = read_vec(&law_h, "parameters")?;
    ensure!(law.len() == 90);
    let empirical = if law_h.link_exists("model_relative_scattering") {
        Some(crate::scattering::EmpiricalProfile::from_product(&law_h)?)
    } else {
        None
    };
    let reference = empirical
        .as_ref()
        .and_then(|p| p.value(45f64.to_radians()))
        .unwrap_or_else(|| scatter::law(45., &law));
    let gains: Vec<_> = (0..=9000)
        .map(|i| {
            (reference
                / empirical
                    .as_ref()
                    .map(|p| p.value((i as f64 / 100.).to_radians()).unwrap_or(f64::NAN))
                    .unwrap_or_else(|| scatter::law(i as f64 / 100., &law)))
            .sqrt()
        })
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
    for aperture in raw.chunks_exact(13 * 36) {
        let states: Vec<_> = aperture
            .chunks_exact(36)
            .map(|v| Frame {
                data: v.try_into().unwrap(),
            })
            .collect();
        let mut chunk = vec![0f64; 13 * np];
        let mut angles = vec![0f64; 13 * np];
        // Each trajectory has exactly one owner. Reducing disjoint entries shares
        // geometry work across all ranks without changing the per-point arithmetic.
        for j in (world.rank() as usize..np).step_by(world.size() as usize) {
            let p = points[j];
            chunk[j * 13..(j + 1) * 13].copy_from_slice(&fit(&states
                .iter()
                .map(|f| f.delay_with_ipp(p, ipp))
                .collect::<Vec<_>>()));
            angles[j * 13..(j + 1) * 13].copy_from_slice(&fit(&states
                .iter()
                .map(|f| f.incidence_cos(p))
                .collect::<Vec<_>>()));
        }
        let mut shared = vec![0.; chunk.len()];
        world.all_reduce_into(&chunk[..], &mut shared[..], SystemOperation::sum());
        coefficients.extend(shared);
        let mut shared = vec![0.; angles.len()];
        world.all_reduce_into(&angles[..], &mut shared[..], SystemOperation::sum());
        incidence_coefficients.extend(shared);
    }
    let mut sums = vec![0.; 2 * looks * np];
    let mut normalized_sums = vec![0.; 2 * looks * np];
    let mut noise_weights = vec![0.; looks * np];
    let mut weights = vec![0.; looks * np];
    let mut planner = FftPlanner::new();
    let sinc = Sinc::new();
    for shard in (world.rank() as usize..cfg.shards).step_by(world.size() as usize) {
        let h = hdf5::File::open(root.join(&cfg.echo_dir).join(format!("rank-{shard:03}.h5")))?;
        ensure!((read_vec(&h, "sample_rate_hz")?[0] - fs).abs() < 1.);
        ensure!((read_vec(&h, "carrier_hz")?[0] - fc).abs() < 1.);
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
            if !(0. ..(cfg.blocks as f64 * 600.)).contains(&t) {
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
                } * fs
                    / nf as f64;
                *z *= (1. + (f + fd[i]) / fc) / nf as f64;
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
                let delay = tau.rem_euclid(ipp);
                let sample = (delay - gate[i]) * fs;
                if sample < 32. || sample > ns as f64 - 33. {
                    continue;
                }
                let phase =
                    std::f64::consts::TAU * (fc * (tau - 2.4) + fd[i] * delay).rem_euclid(1.);
                let angle = mu.clamp(0., 1.).acos().to_degrees() * 100.;
                let gi = (angle.floor() as usize).min(8999);
                let amp =
                    scan_gain * (gains[gi] + (angle - gi as f64) * (gains[gi + 1] - gains[gi]));
                let value = sinc.at(&row[..ns], sample) * C::from_polar(1., phase);
                for look in latest.saturating_sub(1)..=latest.min(looks - 1) {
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
        let dir = cfg.output.clone().unwrap_or_else(|| {
            root.join(if subtile.is_some() {
                "moon-ldem-tycho-full500"
            } else if pool_power {
                "moon-ldem-patch-500m-dense-power"
            } else {
                "moon-ldem-patch-looks"
            })
        });
        std::fs::create_dir_all(&dir)?;
        let name = cfg.name.clone().unwrap_or_else(|| {
            subtile.map_or_else(
                || format!("tile-{tile:03}"),
                |index| format!("part-{index:03}"),
            )
        });
        let temp = dir.join(format!("{name}.tmp.h5"));
        let out = hdf5::File::create(&temp)?;
        out.new_dataset::<f64>()
            .shape((looks, side, side))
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
            .shape((looks, side, side))
            .create("normalized_look_power")?
            .write_raw(&normalized_power)?;
        if pool_power || cfg.pool > 1 {
            let bin = if pool_power { 14 } else { cfg.pool };
            let pooled_side = side / bin;
            let axis: Vec<_> = east
                .chunks_exact(bin)
                .map(|xs| xs.iter().sum::<f64>() / bin as f64)
                .collect();
            save_vec(&out, "pooled_east_km", &axis)?;
            save_vec(
                &out,
                "pooled_north_km",
                &north
                    .chunks_exact(bin)
                    .map(|xs| xs.iter().sum::<f64>() / bin as f64)
                    .collect::<Vec<_>>(),
            )?;
            for (name, values) in [
                ("pooled_look_power", &power),
                ("pooled_normalized_look_power", &normalized_power),
            ] {
                let mut pool = Vec::with_capacity(looks * pooled_side * pooled_side);
                for look in values.chunks_exact(np) {
                    for row in 0..pooled_side {
                        for col in 0..pooled_side {
                            let mut sum = 0.;
                            let mut count = 0;
                            for dy in 0..bin {
                                for dx in 0..bin {
                                    let v = look[(row * bin + dy) * side + col * bin + dx];
                                    if v.is_finite() {
                                        sum += v;
                                        count += 1;
                                    }
                                }
                            }
                            pool.push(if count == bin * bin {
                                sum / count as f64
                            } else {
                                f64::NAN
                            });
                        }
                    }
                }
                out.new_dataset::<f64>()
                    .shape((looks, pooled_side, pooled_side))
                    .create(name)?
                    .write_raw(&pool)?;
            }
            text(&out, "power_pooling", "Each output cell averages separately focused point powers within its own look. Pooling factor and point spacing are stored; all contributing samples must be supported.")?;
        }
        if subtile.is_some() {
            save_vec(
                &out,
                "centre_lon_lat_deg",
                &[lon.to_degrees(), lat.to_degrees()],
            )?;
            let times: Vec<_> = (0..looks)
                .flat_map(|i| {
                    let start = epoch + i as f64 * 900.;
                    [start, start + 1800.]
                })
                .collect();
            save_vec(&out, "utc_look_start_end_s", &times)?;
            text(&out, "terrain_label", &terrain.label)?;
            drop(out);
            std::fs::rename(temp, dir.join(format!("{name}.h5")))?;
            return Ok(());
        }
        save_vec(&out, "normalized_voltage_re_im", &normalized_total)?;
        save_vec(&out, "normalized_noise_weight_square", &normalized_noise)?;
        save_vec(
            &out,
            "incidence_cos_cheby_coefficients",
            &incidence_coefficients,
        )?;
        save_vec(&out, "scattering_law_parameters", &law)?;
        save_vec(
            &out,
            "experiment_settings",
            &[
                epoch,
                fs,
                fc,
                ipp,
                cfg.blocks as f64,
                cfg.looks as f64,
                cfg.shards as f64,
                cfg.step,
                cfg.pool as f64,
            ],
        )?;
        text(&out, "terrain_label", &terrain.label)?;
        text(&out, "normalization", "Per pulse sqrt(S(45deg)/S(incidence)) times sin(elevation)^-1.37 applied to complex voltage. Net elevation power gain assumed sin(el)^2.74; independent directional Tx pattern unavailable. Radial incidence, no terrain facet normals or shadowing. Raw and normalized complex sums retained; noise weights propagated separately.")?;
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
            &(0..looks)
                .flat_map(|i| {
                    let start = epoch + i as f64 * 900.;
                    [start, start + 1800.]
                })
                .collect::<Vec<_>>(),
        )?;
        text(&out,"processing","Bilinearly interpolated LOLA LDEM_64 radial surface in Moon_ME (DE440 ME421-aligned frame); CSPICE cached two-way delays evaluated separately per terrain pixel; native-bandwidth inverse-filtered echoes, 64-tap fractional delay, positive RF radial weighting and Hann aperture. Separate configured 30-minute looks; no temporal averaging. No angular Jacobian or terrain shadowing. Overlapping looks are correlated and must not be treated as independent measurements.")?;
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
            .shape((cfg.blocks, np, 3))
            .deflate(3)
            .create("opposite_branch_candidate_xyz_km")?
            .write_raw(&conjugates)?;
        text(&out,"ambiguity","Candidate equal-range/equal-Doppler spherical mirror points per ten-minute midpoint. Kernel assembly must propagate neighborhoods of these points through the recorded pulse epochs, fractional range response and actual focus weights. Candidate coordinates are not response coefficients.")?;
        drop(out);

        std::fs::rename(temp, dir.join(format!("{name}.h5")))?;
    }
    Ok(())
}
pub fn cli_four_mhz() -> Result<()> {
    let mpi = mpi::initialize().unwrap();
    let world = mpi.world();
    let root = std::env::args_os().nth(1).unwrap();
    let tile: usize = std::env::args()
        .nth(2)
        .ok_or_else(|| anyhow::anyhow!("missing tile index"))?
        .parse()
        .or_else(|e| {
            if std::env::args().nth(2).as_deref() == Some("count") {
                Ok(usize::MAX)
            } else {
                Err(e)
            }
        })?;
    if let Err(e) = run(Path::new(&root), &world, tile, &Config::four_mhz()) {
        eprintln!("{e:#}");
        world.abort(1);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn waveform_configuration_preserves_distinct_sampling_and_ipp() {
        let a = Config::four_mhz();
        let b = Config::lfm300(32);
        assert_eq!(
            (a.fs, a.ipp, a.shards, a.blocks, a.looks),
            (4e6, 0.062, 128, 24, 15)
        );
        assert_eq!(
            (b.fs, b.ipp, b.shards, b.blocks, b.looks),
            (400e3, 0.063, 32, 3, 1)
        );
        assert_eq!((b.side - 1) as f64 * b.step, 200.);
        assert_eq!(b.step * b.pool as f64, 1.);
        assert_eq!(crate::stamp(b.epoch), "2026-11-26 18:00:00 UTC");
    }
}
