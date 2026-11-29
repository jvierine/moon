//! Native-bandwidth, per-experiment empirical scattering law from detected echo powers.
use crate::{scattering::EmpiricalProfile, *};
use anyhow::{ensure, Result};
use mpi::{collective::SystemOperation, traits::*};
use std::path::Path;
pub fn fit_native(
    root: &Path,
    w: &mpi::topology::SimpleCommunicator,
    cfg: &crate::patch_focus::Config,
) -> Result<()> {
    let sector = hdf5::File::open(root.join("sector-states.h5"))?;
    let g = if sector.link_exists("prediction_utc_s") {
        sector
    } else {
        hdf5::File::open(root.join("geometry-rust.h5"))?
    };
    let gt = read_vec(
        &g,
        if g.link_exists("prediction_utc_s") {
            "prediction_utc_s"
        } else {
            "utc_s"
        },
    )?;
    let gn = read_vec(&g, "near_delay_s")?;
    let h = hdf5::File::open(
        root.join(&cfg.echo_dir)
            .join(format!("rank-{:03}.h5", w.rank())),
    )?;
    let t = read_vec(&h, "utc_s")?;
    let gate = read_vec(&h, "gate_start_s")?;
    let el = if h.link_exists("elevation_deg") {
        read_vec(&h, "elevation_deg")?
    } else {
        let inv: Vec<crate::Entry> =
            serde_json::from_slice(&std::fs::read(root.join("inventory-rust.json"))?)?;
        let mut points: Vec<_> = inv
            .iter()
            .flat_map(|e| [(e.first.utc, e.first.el), (e.last.utc, e.last.el)])
            .collect();
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        points.dedup_by(|a, b| a.0 == b.0);
        let x: Vec<_> = points.iter().map(|p| p.0).collect();
        let y: Vec<_> = points.iter().map(|p| p.1).collect();
        t.iter().map(|v| interp(&x, &y, *v)).collect()
    };
    let fs = read_vec(&h, "sample_rate_hz")?[0];
    let ipp = read_vec(&h, "ipp_s")?[0];
    let ds = h.dataset("complex_echo")?;
    let ns = ds.shape()[1];
    let v = ds.read_raw::<f32>()?;
    let resp = if h.link_exists("inverse_filter_response_re_im") {
        read_vec(&h, "inverse_filter_response_re_im")?
    } else {
        read_vec(&h, "point_response_real")?
            .iter()
            .flat_map(|v| [*v, 0.])
            .collect()
    };
    let response_area = resp
        .chunks_exact(2)
        .map(|z| z[0] * z[0] + z[1] * z[1])
        .sum::<f64>()
        * LIGHT
        / (2. * fs);
    ensure!(response_area > 0., "range response area");
    let mut bins = vec![0f64; 90 * 5];
    let mut radial = vec![0f64; 2501 * 4];
    let epoch = cfg.epoch;
    let duration = cfg.blocks as f64 * 600.;
    for (i, &utc) in t.iter().enumerate() {
        if !(epoch..epoch + duration).contains(&utc) {
            continue;
        }

        let near = interp(&gt, &gn, utc);
        let d = near * LIGHT / 2. + 1737.4;
        let order = (near / ipp).floor();
        let range = |j: usize| (gate[i] + j as f64 / fs + order * ipp) * LIGHT / 2.;
        let row = &v[i * ns * 2..(i + 1) * ns * 2];
        let power = |j: usize| {
            let z = &row[2 * j..2 * j + 2];
            (z[0] as f64).powi(2) + (z[1] as f64).powi(2)
        };
        let mut noise = 0.;
        let mut n = 0.;
        for j in 0..ns {
            let r = range(j) - near * LIGHT / 2.;
            if (2000. ..2200.).contains(&r) {
                noise += power(j);
                n += 1.;
            }
        }
        ensure!(n > 50., "off-Moon receive support");
        noise /= n;
        let wt = (0.5 - 0.5 * (std::f64::consts::TAU * (utc - epoch) / duration).cos()).powi(2);
        let beam = el[i].to_radians().sin().powf(-2.74);
        for j in 0..ns {
            let r = range(j);
            let offset = r - near * LIGHT / 2.;
            let p = power(j);
            let k = (offset + 250.).floor() as isize;
            if (0..2501).contains(&k) {
                let q = &mut radial[k as usize * 4..k as usize * 4 + 4];
                q[0] += wt * p;
                q[1] += wt * noise;
                q[2] += wt;
                q[3] += wt * (p - noise) * beam;
            }
            let mu = (d * d - 1737.4f64.powi(2) - r * r) / (2. * 1737.4 * r);
            if !(0. ..1.).contains(&mu) || offset < 1. {
                continue;
            }
            let theta = mu.acos();
            let area = std::f64::consts::TAU * 1737.4 * r / d;
            let factor = area * (d / r).powi(4) * response_area;
            let b = theta.to_degrees().floor() as usize;
            let q = &mut bins[b * 5..b * 5 + 5];
            q[0] += wt * (p - noise) * beam;
            q[1] += wt * factor;
            q[2] += wt * factor * theta;
            q[3] += wt * noise * beam;
            q[4] += 1.;
        }
    }
    let mut all = vec![0f64; bins.len()];
    w.all_reduce_into(&bins[..], &mut all[..], SystemOperation::sum());
    let mut rr = vec![0.; radial.len()];
    w.all_reduce_into(&radial[..], &mut rr[..], SystemOperation::sum());
    if w.rank() == 0 {
        let mut x = vec![];
        let mut y = vec![];
        let mut floor = vec![];
        let mut signed = vec![f64::NAN; 90];
        // The observed leading-edge transition is not an angular scattering tail.
        // Preserve all signed bins, but start the positive model at the strongest
        // supported central bin; no central extrapolation or timing adjustment.
        let first_bin = (2..15)
            .filter(|b| all[b * 5 + 1] > 0. && all[b * 5] > 0.)
            .max_by(|a, b| (all[a * 5] / all[a * 5 + 1]).total_cmp(&(all[b * 5] / all[b * 5 + 1])))
            .unwrap_or(2);
        for b in 0..90 {
            let q = &all[b * 5..b * 5 + 5];
            if q[1] > 0. {
                signed[b] = q[0] / q[1];
            }
            if b >= first_bin && q[1] > 0. && q[0] > 0. {
                x.push(q[2] / q[1]);
                y.push(q[0] / q[1]);
                floor.push(q[3] / q[1]);
            }
        }
        ensure!(x.len() > 75, "insufficient angular support");
        let model = EmpiricalProfile::smooth_fit(x.clone(), y.clone())?;
        let reference = model.value(45f64.to_radians()).unwrap();
        let tmp = root.join("scattering-law-native.tmp.h5");
        let out = hdf5::File::create(&tmp)?;
        save_vec(
            &out,
            "maximum_smoothing_change_db",
            &[model
                .log_power
                .iter()
                .zip(&y)
                .map(|(a, b)| 10. / 10f64.ln() * (a - b.ln()).abs())
                .fold(0f64, f64::max)],
        )?;
        save_vec(&out, "minimum_model_angle_bin", &[first_bin as f64])?;
        save_vec(&out, "sample_rate_hz", &[fs])?;
        save_vec(&out, "carrier_hz", &[cfg.fc])?;
        save_vec(&out, "ipp_s", &[ipp])?;
        save_vec(&out, "incidence_angle_rad", &x)?;
        save_vec(&out, "empirical_relative_scattering", &y)?;
        save_vec(
            &out,
            "model_relative_scattering",
            &model.log_power.iter().map(|v| v.exp()).collect::<Vec<_>>(),
        )?;
        save_vec(&out, "noise_per_unit_jacobian", &floor)?;
        save_vec(&out, "signed_angular_scattering", &signed)?;
        save_vec(
            &out,
            "parameters",
            &(0..90)
                .map(|i| {
                    model
                        .value((i as f64 + 0.5).to_radians())
                        .map(|v| 10. * (v / reference).log10())
                        .unwrap_or(f64::NAN)
                })
                .collect::<Vec<_>>(),
        )?;
        save_vec(&out, "native_range_response_area_km", &[response_area])?;
        save_vec(&out, "utc_extent_s", &[epoch, epoch + duration])?;
        save_vec(
            &out,
            "range_from_predicted_leading_edge_km",
            &(0..2501).map(|i| i as f64 - 250.).collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "decoded_power",
            &rr.chunks_exact(4)
                .map(|q| if q[2] > 0. { q[0] / q[2] } else { f64::NAN })
                .collect::<Vec<_>>(),
        )?;
        save_vec(
            &out,
            "noise_power",
            &rr.chunks_exact(4)
                .map(|q| if q[2] > 0. { q[1] / q[2] } else { f64::NAN })
                .collect::<Vec<_>>(),
        )?;
        text(&out,"model","Independent per-experiment empirical law from native decoded powers, per-pulse off-Moon noise subtraction and sin(elevation)^-2.74 correction, Hann-squared aperture weights, finite-distance annular area, range^-4 and measured inverse-filter response area. Penalized log-power smooth fit with curvature penalty 64 on the degree scale; endpoint weights 1000. Measured power is retained separately. No extrapolation outside positive measured support; leading-edge transition and unresolved central cap are unsupported; the model begins at the strongest central supported bin. No receive-delay calibration has been inferred from the profile. Effective relative scattering, not absolute cross section. Spherical annular geometry; terrain scatter and opposite-hemisphere contributions are not separately identified.")?;
        println!(
            "Native-bandwidth law: {} supported nodes, {:.3}–{:.3} deg; response area {:.6} km",
            x.len(),
            x[0].to_degrees(),
            x.last().unwrap().to_degrees(),
            response_area
        );
        drop(out);
        std::fs::rename(tmp, root.join("scattering-law-native.h5"))?;
    }
    Ok(())
}
