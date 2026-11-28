//! Full-Moon empirical source-variance prior from actual hourly decoded echo powers.
use anyhow::{ensure, Result};
use lunar_sar::{mapping::DiskGrid, response, scattering::EmpiricalProfile, *};
use mpi::{collective::SystemOperation, traits::*};
use std::path::Path;
fn sum(w: &impl CommunicatorCollectives, v: &[f64]) -> Vec<f64> {
    let mut out = vec![0.; v.len()];
    w.all_reduce_into(v, &mut out[..], SystemOperation::sum());
    out
}
fn run(root: &Path, w: &impl CommunicatorCollectives) -> Result<()> {
    ensure!(w.size() == 128, "128 hourly shards");
    let dir = root.join("full-hour");
    let g = hdf5::File::open(dir.join("surface-poses.h5"))?;
    let disk = DiskGrid::read(&g)?;
    let ext = read_vec(&g, "utc_extent_s")?;
    ensure!(ext[1] - ext[0] == 3600., "one-hour input required");
    let mid = (ext[0] + ext[1]) / 2.;
    let h = hdf5::File::open(dir.join(format!("echoes-{:03}.h5", w.rank())))?;
    let t = read_vec(&h, "utc_s")?;
    let grid = read_vec(&h, "coarse_relative_range_grid_km")?;
    let nr = grid[2] as usize;
    let v = h.dataset("coarse_re_im")?.read_raw::<f32>()?;
    let mut power = vec![0.; nr];
    let mut weights = vec![0.; nr];
    let mut totals = [0.; 3];
    for (ti, time) in t.iter().enumerate() {
        let q = (time - mid) / 1800.;
        let wt = 0.5 + 0.5 * (std::f64::consts::PI * q).cos();
        totals[0] += wt;
        totals[1] += wt * wt;
        totals[2] += 1.;
        for j in 0..nr {
            let at = (ti * nr + j) * 2;
            let a = v[at] as f64;
            let b = v[at + 1] as f64;
            if a.is_finite() && b.is_finite() {
                power[j] += wt * wt * (a * a + b * b);
                weights[j] += wt * wt;
            }
        }
    }
    let total = sum(w, &totals);
    ensure!(total[2] == 58065., "hour profile count {}", total[2]);
    let power = sum(w, &power);
    let weights = sum(w, &weights);
    let mean: Vec<_> = power
        .iter()
        .zip(&weights)
        .map(|(p, w)| if *w > 0. { p / w } else { f64::NAN })
        .collect();
    let mut off: Vec<_> = (0..nr)
        .filter(|j| {
            let r = grid[0] + *j as f64 * grid[1];
            r >= 20. && r <= 80. && weights[*j] > 0.99 * total[1]
        })
        .map(|j| mean[j])
        .collect();
    off.sort_by(f64::total_cmp);
    ensure!(off.len() > 20, "off-Moon support");
    let noise = off[off.len() / 2];
    let enbw = total[1] / (0.062 * total[0].powi(2));
    let coherent_noise = noise * total[1] / total[0].powi(2);
    let (psf, gain) = response::coarse_psf(&read_vec(&h, "inverse_filter_response")?);
    let response_area = psf.iter().map(|z| z.norm_sqr()).sum::<f64>() * LIGHT / (2. * 32e6);
    drop(psf);
    let mut bins = vec![0.; 90 * 4];
    let mut signed = vec![f64::NAN; nr];
    let mut angle = vec![f64::NAN; nr];
    for j in 0..nr {
        let r = grid[0] + j as f64 * grid[1];
        let range = disk.d + r;
        let z = (disk.d * disk.d + 1737.4f64.powi(2) - range * range) / (2. * disk.d);
        if z < 1737.4f64.powi(2) / disk.d || z > 1737.4 || weights[j] < 0.99 * total[1] {
            continue;
        }
        let theta = ((disk.d * z - 1737.4f64.powi(2)) / (1737.4 * range))
            .clamp(-1., 1.)
            .acos();
        let area = 2. * std::f64::consts::PI * 1737.4 * range / disk.d;
        let rgain = (disk.d / range).powi(4);
        let factor = area * rgain * gain * gain * response_area;
        signed[j] = (mean[j] - noise) / factor;
        angle[j] = theta;
        let b = (theta.to_degrees().floor() as usize).min(89);
        bins[b * 4] += mean[j] - noise;
        bins[b * 4 + 1] += factor;
        bins[b * 4 + 2] += theta * factor;
        bins[b * 4 + 3] += 1.;
    }
    if w.rank() == 0 {
        let mut x = vec![];
        let mut y = vec![];
        let mut floor = vec![];
        for b in 0..90 {
            let q = &bins[b * 4..b * 4 + 4];
            if q[3] > 0. && q[0] > 0. && b >= 2 {
                x.push(q[2] / q[1]);
                y.push(q[0] / q[1]);
                floor.push(noise * q[3] / q[1]);
            }
        }
        let profile = EmpiricalProfile::slightly_smoothed(x.clone(), y.clone())?;
        let out = hdf5::File::create(dir.join("empirical-profile.tmp.h5"))?;
        save_vec(
            &out,
            "model_relative_scattering",
            &profile
                .log_power
                .iter()
                .map(|v| v.exp())
                .collect::<Vec<_>>(),
        )?;
        let change = profile
            .log_power
            .iter()
            .zip(&y)
            .map(|(a, b)| (a - b.ln()).abs() * 10. / 10f64.ln())
            .fold(0f64, f64::max);
        save_vec(&out, "maximum_smoothing_change_db", &[change])?;
        for (key, a) in [
            ("incidence_angle_rad", x),
            ("empirical_relative_scattering", y),
            ("noise_per_unit_jacobian", floor),
            ("radial_bin_statistics", bins),
            ("signed_per_range_scattering", signed),
            ("per_range_incidence_rad", angle),
            ("mean_decoded_power", mean),
            ("per_range_weight", weights),
        ] {
            save_vec(&out, key, &a)?;
        }
        save_vec(&out, "utc_extent_s", &ext)?;
        save_vec(&out, "relative_range_grid_km", &grid)?;
        save_vec(
            &out,
            "normalization",
            &[
                noise,
                coherent_noise,
                enbw,
                gain,
                response_area,
                total[0],
                total[1],
                total[2],
            ],
        )?;
        text(&out,"model","Measured hourly angular profile with light local second-difference smoothing in log power, followed by shape-preserving interpolation. Initial curvature penalty 0.25 on the one-degree angular scale, reduced if any node changes by more than 0.35 dB. First/last two bins have weight 1000 to preserve the measured central and limb tails. No parametric tail or extrapolation. Original signed radial estimates and measured angular means retained. Annular area, range^-4, stored filter peak gain and integrated squared point response included. Relative uncalibrated source variance; beam/polarization folded into it.")?;
        text(&out,"use_in_inverse","This is a full-Moon apparent source-variance initialization. The joint inverse problem must propagate it through all complex source-to-patch responses before taking squared magnitude, include outside-patch and opposite-hemisphere sources, and retain unresolved central-cap and limb-support nuisance components. The optional display approximation uses two local branch contributions, midpoint Jacobian and Hann Doppler ENBW; it is not the full coupled inverse solution.")?;
        text(&out, "processing", include_str!("scattering-hour.rs"))?;
        drop(out);
        std::fs::rename(
            dir.join("empirical-profile.tmp.h5"),
            dir.join("empirical-profile.h5"),
        )?;
        println!("One-hour empirical profile: {} measured bins, {:.3}..{:.3} deg; raw noise {noise:.6e}; coherent noise {coherent_noise:.6e}; Doppler ENBW {enbw:.9} Hz; range-response area {response_area:.6} km; gain {gain:.6}",profile.angle.len(),profile.angle[0].to_degrees(),profile.angle.last().unwrap().to_degrees());
    }
    Ok(())
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    if let Err(e) = run(Path::new(&a[1]), &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1);
    }
    Ok(())
}
