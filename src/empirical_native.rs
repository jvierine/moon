//! Native-bandwidth, per-experiment empirical scattering law from detected echo powers.
use crate::{scattering::EmpiricalProfile, *};
use anyhow::{ensure, Result};
use mpi::{collective::SystemOperation, traits::*};
use std::path::Path;
/// Options of the native law fit. Defaults reproduce the original behaviour: one shard per rank,
/// the window cfg.epoch .. cfg.epoch + 600 s x cfg.blocks, no geometry corrections or pulse mask.
#[derive(Clone, Debug, Default)]
pub struct NativeLawOptions {
    /// UTC window (s) of the fit; None uses the Config blocks.
    pub window: Option<(f64, f64)>,
    /// Added to the pulse UTC before evaluating the predicted leading edge (s).
    pub time_offset: f64,
    /// Added to the predicted leading-edge delay (s).
    pub delay_bias: f64,
    /// Sorted masked pulse UTCs (s), excluded from the fit.
    pub mask: Vec<f64>,
    /// Output file name in the root; None is scattering-law-native.h5.
    pub output: Option<String>,
    /// Angle bins of this width (degrees) up to fine_upto_deg, then 1 degree; 0 keeps 1 degree.
    pub fine_deg: f64,
    pub fine_upto_deg: f64,
    /// Smallest depth behind the predicted leading edge (km) used; None is 1 km.
    pub min_depth_km: Option<f64>,
    /// Light smoothing (<= 0.35 dB node changes) instead of the smooth fit, keeping a sharp
    /// quasi-specular peak.
    pub light_smoothing: bool,
}
pub fn fit_native(
    root: &Path,
    w: &mpi::topology::SimpleCommunicator,
    cfg: &crate::patch_focus::Config,
) -> Result<()> {
    fit_native_with(root, w, cfg, &NativeLawOptions::default())
}
pub fn fit_native_with(
    root: &Path,
    w: &mpi::topology::SimpleCommunicator,
    cfg: &crate::patch_focus::Config,
    opt: &NativeLawOptions,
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
    let (epoch, duration) = match opt.window {
        Some((a, b)) => (a, b - a),
        None => (cfg.epoch, cfg.blocks as f64 * 600.),
    };
    ensure!(duration > 0., "empty law window");
    // Angle bin edges (degrees).
    let mut edges: Vec<f64> = Vec::new();
    if opt.fine_deg > 0. {
        let nfine = (opt.fine_upto_deg / opt.fine_deg).round() as usize;
        edges.extend((0..nfine).map(|i| i as f64 * opt.fine_deg));
    }
    let first_whole = edges.last().map_or(0, |e| (e + opt.fine_deg).round() as usize);
    edges.extend((first_whole..=90).map(|d| d as f64));
    let nbins = edges.len() - 1;
    let min_depth = opt.min_depth_km.unwrap_or(1.);
    let mut bins = vec![0f64; nbins * 5];
    let mut radial = vec![0f64; 2501 * 4];
    let (mut fs, mut ipp, mut response_area) = (f64::NAN, f64::NAN, f64::NAN);
    let mut used = 0f64;
    let mut shard = w.rank() as usize;
    while shard < cfg.shards {
        let h = hdf5::File::open(root.join(&cfg.echo_dir).join(format!("rank-{shard:03}.h5")))?;
        shard += w.size() as usize;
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
        fs = read_vec(&h, "sample_rate_hz")?[0];
        ipp = read_vec(&h, "ipp_s")?[0];
        let ds = h.dataset("complex_echo")?;
        let ns = ds.shape()[1];
        let resp = if h.link_exists("inverse_filter_response_re_im") {
            read_vec(&h, "inverse_filter_response_re_im")?
        } else {
            read_vec(&h, "point_response_real")?
                .iter()
                .flat_map(|v| [*v, 0.])
                .collect()
        };
        response_area = resp
            .chunks_exact(2)
            .map(|z| z[0] * z[0] + z[1] * z[1])
            .sum::<f64>()
            * LIGHT
            / (2. * fs);
        ensure!(response_area > 0., "range response area");
        // Rows inside the window, read in chunks of 64 pulses.
        let lo = t.partition_point(|&u| u < epoch);
        let hi = t.partition_point(|&u| u < epoch + duration);
        let mut c0 = lo;
        while c0 < hi {
            let c1 = (c0 + 64).min(hi);
            let block = ds.read_slice::<f32, _, ndarray::Ix3>(ndarray::s![c0..c1, .., ..])?;
            let v = block.as_slice().ok_or_else(|| anyhow::anyhow!("non-contiguous echo block"))?;
            for i in c0..c1 {
                let utc = t[i];
                if !(epoch..epoch + duration).contains(&utc) || (!opt.mask.is_empty() && crate::is_masked(&opt.mask, utc)) {
                    continue;
                }
                used += 1.;
                let near = interp(&gt, &gn, utc + opt.time_offset) + opt.delay_bias;
                let d = near * LIGHT / 2. + 1737.4;
                let order = (near / ipp).floor();
                let range = |j: usize| (gate[i] + j as f64 / fs + order * ipp) * LIGHT / 2.;
                let row = &v[(i - c0) * ns * 2..(i - c0 + 1) * ns * 2];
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
                    if !(0. ..1.).contains(&mu) || offset < min_depth {
                        continue;
                    }
                    let theta = mu.acos();
                    let area = std::f64::consts::TAU * 1737.4 * r / d;
                    let factor = area * (d / r).powi(4) * response_area;
                    let b = edges.partition_point(|e| *e <= theta.to_degrees()).saturating_sub(1).min(nbins - 1);
                    let q = &mut bins[b * 5..b * 5 + 5];
                    q[0] += wt * (p - noise) * beam;
                    q[1] += wt * factor;
                    q[2] += wt * factor * theta;
                    q[3] += wt * noise * beam;
                    q[4] += 1.;
                }
            }
            c0 = c1;
        }
    }
    let mut pulses = [0f64];
    w.all_reduce_into(&[used], &mut pulses[..], SystemOperation::sum());
    let mut all = vec![0f64; bins.len()];
    w.all_reduce_into(&bins[..], &mut all[..], SystemOperation::sum());
    let mut rr = vec![0.; radial.len()];
    w.all_reduce_into(&radial[..], &mut rr[..], SystemOperation::sum());
    if w.rank() == 0 {
        let mut x = vec![];
        let mut y = vec![];
        let mut floor = vec![];
        let mut signed = vec![f64::NAN; nbins];
        // The observed leading-edge transition is not an angular scattering tail.
        // Preserve all signed bins, but start the positive model at the strongest
        // supported central bin; no central extrapolation or timing adjustment.
        // Smallest supported angle: depth = R (1 - cos theta), theta ~ sqrt(2 depth / R).
        let theta_min = (2. * min_depth / 1737.4).sqrt().to_degrees();
        let first_bin = (0..nbins)
            .filter(|&b| edges[b] >= theta_min && edges[b] < 15.)
            .filter(|b| all[b * 5 + 1] > 0. && all[b * 5] > 0.)
            .max_by(|a, b| (all[a * 5] / all[a * 5 + 1]).total_cmp(&(all[b * 5] / all[b * 5 + 1])))
            .unwrap_or(2);
        for b in 0..nbins {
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
        let model = if opt.light_smoothing {
            EmpiricalProfile::slightly_smoothed(x.clone(), y.clone())?
        } else {
            EmpiricalProfile::smooth_fit(x.clone(), y.clone())?
        };
        let reference = model.value(45f64.to_radians()).unwrap();
        let name = opt.output.clone().unwrap_or_else(|| "scattering-law-native.h5".into());
        let tmp = root.join(format!("{name}.tmp"));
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
        save_vec(&out, "angle_bin_edges_deg", &edges)?;
        save_vec(&out, "minimum_depth_km", &[min_depth])?;
        save_vec(&out, "light_smoothing", &[if opt.light_smoothing { 1. } else { 0. }])?;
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
        save_vec(&out, "pulses_used", &pulses)?;
        save_vec(&out, "time_offset_s", &[opt.time_offset])?;
        save_vec(&out, "delay_bias_s", &[opt.delay_bias])?;
        save_vec(&out, "pulse_mask_applied", &[if opt.mask.is_empty() { 0. } else { 1. }])?;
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
        println!("{} pulses used", pulses[0]);
        println!(
            "Native-bandwidth law: {} supported nodes, {:.3}–{:.3} deg; response area {:.6} km",
            x.len(),
            x[0].to_degrees(),
            x.last().unwrap().to_degrees(),
            response_area
        );
        drop(out);
        std::fs::rename(tmp, root.join(&name))?;
    }
    Ok(())
}
