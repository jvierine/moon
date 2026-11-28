//! Empirical radial scattering fit with finite-distance cell area and off-Moon noise.
use anyhow::{ensure, Result};
use lunar_sar::{mapping::DiskGrid, scattering::*, spice::*, *};
use mpi::{collective::SystemOperation, traits::*};
use num_complex::Complex64 as C;
use std::path::Path;
fn reduce(w: &impl CommunicatorCollectives, a: &[f64]) -> Vec<f64> {
    let mut out = vec![0.; a.len()];
    w.all_reduce_into(a, &mut out[..], SystemOperation::sum());
    out
}
fn geometry(g: &DiskGrid, ir: usize, jf: usize, b: usize) -> Option<(f64, f64, usize)> {
    let xyz = g.at(ir, jf, b)?;
    let range = g.d + g.grid[2] + ir as f64 * g.grid[3];
    let z = (g.d * g.d + 1737.4f64.powi(2) - range * range) / (2. * g.d);
    let y = xyz
        .iter()
        .zip(g.north)
        .map(|(a, b)| a * b)
        .sum::<f64>()
        .abs();
    let theta = ((g.d * z - 1737.4f64.powi(2)) / (1737.4 * range))
        .clamp(-1., 1.)
        .acos();
    let jac = 1737.4 * range * range / (2. * 440e6 / LIGHT * norm(g.ud) * g.d * g.d * y);
    let gain = (g.d / range).powi(4);
    let rho = (1737.4f64.powi(2) - z * z).max(0.).sqrt();
    if y < 50. || y < 0.2 * rho {
        return None;
    }
    let x: f64 = xyz.iter().zip(g.ed).map(|(a, b)| a * b).sum();
    let sector = (((x / rho + 1.) * 4.).floor() as usize).min(7);
    Some((theta, jac * gain, sector))
}
fn run(root: &Path, w: &impl CommunicatorCollectives) -> Result<()> {
    ensure!(w.size() == 128, "128 input shards");
    let dir = root.join("full-20m");
    let h = hdf5::File::open(dir.join("focused-disk.h5"))?;
    let g = DiskGrid::read(&h)?;
    let nr = g.grid[0] as usize;
    let nf = g.grid[1] as usize;
    let n = 2 * nr * nf;
    let extent = read_vec(&h, "utc_extent_s")?;
    let mid = (extent[0] + extent[1]) / 2.;
    let e = hdf5::File::open(dir.join(format!("echoes-{:03}.h5", w.rank())))?;
    let times = read_vec(&e, "utc_s")?;
    let rg = read_vec(&e, "coarse_relative_range_grid_km")?;
    let nv = rg[2] as usize;
    let v = e.dataset("coarse_re_im")?.read_raw::<f32>()?;
    let off: Vec<_> = (0..nv)
        .filter(|j| {
            let r = rg[0] + *j as f64 * rg[1];
            (20. ..=80.).contains(&r)
        })
        .collect();
    let no = off.len();
    let mut ws = vec![0.; no];
    let mut variance = vec![0.; no];
    let mut sums = vec![0.; no * 5 * 2];
    for (ti, t) in times.iter().enumerate() {
        let dt = t - mid;
        let wt = 0.5 + 0.5 * (std::f64::consts::PI * dt / 600.).cos();
        for (k, j) in off.iter().enumerate() {
            let at = (ti * nv + j) * 2;
            let x = C::new(v[at] as f64, v[at + 1] as f64);
            if !x.re.is_finite() || !x.im.is_finite() {
                continue;
            }
            ws[k] += wt;
            variance[k] += wt * wt * x.norm_sqr();
            for (f, freq) in [-7., -3., 0., 3., 7.].iter().enumerate() {
                let z = x * C::from_polar(wt, -2. * std::f64::consts::PI * freq * dt);
                sums[(k * 5 + f) * 2] += z.re;
                sums[(k * 5 + f) * 2 + 1] += z.im;
            }
        }
    }
    let ws = reduce(w, &ws);
    let variance = reduce(w, &variance);
    let sums = reduce(w, &sums);
    let mut white = vec![];
    let mut measured = vec![];
    for k in 0..no {
        if ws[k] > 0. {
            white.push(variance[k] / ws[k].powi(2));
            for f in 0..5 {
                let at = (k * 5 + f) * 2;
                measured.push((sums[at].powi(2) + sums[at + 1].powi(2)) / ws[k].powi(2));
            }
        }
    }
    ensure!(white.len() > 20, "off-Moon receive support");
    white.sort_by(f64::total_cmp);
    measured.sort_by(f64::total_cmp);
    let white_noise = white[white.len() / 2];
    let empirical_noise = measured[measured.len() / 2] / 2f64.ln();
    let noise = white_noise.max(empirical_noise);
    if w.rank() == 0 {
        println!("Off-Moon coherent power: independent-pulse prediction {white_noise:.6e}, empirical median/log(2) {empirical_noise:.6e}; using {noise:.6e}");
    }
    drop(v);
    drop(e);
    let power = read_vec(&h, "focused_power")?;
    let mut bins = vec![0.; 90 * 4];
    let mut sectors = vec![0.; 8 * 90 * 4];
    for ir in (w.rank() as usize..nr).step_by(w.size() as usize) {
        for b in 0..2 {
            for jf in 0..nf {
                let pi = (b * nr + ir) * nf + jf;
                let p = power[pi];
                if !p.is_finite() {
                    continue;
                }
                let Some((theta, j, sector)) = geometry(&g, ir, jf, b) else {
                    continue;
                };
                let bin = (theta.to_degrees().floor() as usize).min(89);
                bins[bin * 4] += p;
                bins[bin * 4 + 1] += j;
                bins[bin * 4 + 2] += 1.;
                bins[bin * 4 + 3] += theta * j;
                for (k, value) in [p, j, 1., theta * j].into_iter().enumerate() {
                    sectors[(sector * 90 + bin) * 4 + k] += value;
                }
            }
        }
    }
    let bins = reduce(w, &bins);
    let sectors = reduce(w, &sectors);
    let mut angles = vec![];
    let mut means = vec![];
    let mut floors = vec![];
    for i in 0..90 {
        let a = &bins[i * 4..i * 4 + 4];
        if i >= 2 && a[2] > 50. && a[0] - noise * a[2] > 0. {
            angles.push(a[3] / a[1]);
            means.push((a[0] - noise * a[2]) / a[1]);
            floors.push(noise * a[2] / a[1]);
        }
    }
    ensure!(
        angles.len() > 40,
        "insufficient angular scattering coverage"
    );
    let profile = EmpiricalProfile::new(angles.clone(), means.clone())?;
    let mut validation = vec![];
    for sector in 0..8 {
        let (mut tx, mut ty) = (vec![], vec![]);
        for i in 2..90 {
            let total = &bins[i * 4..i * 4 + 4];
            let held = &sectors[(sector * 90 + i) * 4..(sector * 90 + i) * 4 + 4];
            let count = total[2] - held[2];
            let j = total[1] - held[1];
            let p = total[0] - held[0] - noise * count;
            if count > 50. && p > 0. {
                tx.push((total[3] - held[3]) / j);
                ty.push(p / j);
            }
        }
        let training = EmpiricalProfile::new(tx, ty)?;
        for i in 2..90 {
            let held = &sectors[(sector * 90 + i) * 4..(sector * 90 + i) * 4 + 4];
            if held[2] > 50. {
                let theta = held[3] / held[1];
                if let Some(model) = training.value(theta) {
                    let observed = held[0] / held[1];
                    let predicted = model + noise * held[2] / held[1];
                    validation.extend([
                        sector as f64,
                        i as f64,
                        theta,
                        10. * (observed / predicted).log10(),
                    ]);
                }
            }
        }
    }
    if w.rank() == 0 {
        let rms = (validation.chunks_exact(4).map(|r| r[3] * r[3]).sum::<f64>()
            / (validation.len() / 4) as f64)
            .sqrt();
        println!("Measured angular profile: {} bins, {:.3}..{:.3} degrees; no parametric shape or smoothing. Held-out Doppler-sector RMS {rms:.3} dB (includes regional scattering variations)",angles.len(),angles[0].to_degrees(),angles.last().unwrap().to_degrees());
    }
    let mut signal = vec![0.; n];
    let mut signed = vec![0.; n];
    let mut mask = vec![0.; n];
    for ir in (w.rank() as usize..nr).step_by(w.size() as usize) {
        for b in 0..2 {
            for jf in 0..nf {
                let pi = (b * nr + ir) * nf + jf;
                if !power[pi].is_finite() {
                    continue;
                }
                let Some((theta, j, _)) = geometry(&g, ir, jf, b) else {
                    continue;
                };
                let Some(empirical) = profile.value(theta) else {
                    continue;
                };
                let s = empirical * j;
                if s > 0. {
                    signal[pi] = s;
                    signed[pi] = (power[pi] - noise) / s;
                    mask[pi] = if theta >= angles[0]
                        && theta <= *angles.last().unwrap()
                        && s >= 3. * noise
                    {
                        1.
                    } else {
                        0.
                    };
                }
            }
        }
    }
    let mut signal = reduce(w, &signal);
    let mut signed = reduce(w, &signed);
    let mask = reduce(w, &mask);
    if w.rank() == 0 {
        for i in 0..n {
            if signal[i] == 0. {
                signed[i] = f64::NAN;
                signal[i] = f64::NAN;
            }
        }
        let tmp = dir.join("scattering-law.tmp.h5");
        let out = hdf5::File::create(&tmp)?;
        for (k, a) in [
            ("expected_scattered_power", signal),
            ("signed_noise_subtracted_relative_backscatter", signed),
            ("display_support_mask", mask),
        ] {
            out.new_dataset::<f64>()
                .shape((2, nr, nf))
                .deflate(4)
                .create(k)?
                .write_raw(&a)?;
        }
        save_vec(
            &out,
            "off_moon_noise_power",
            &[noise, white_noise, empirical_noise],
        )?;
        save_vec(&out, "incidence_angle_rad", &angles)?;
        save_vec(&out, "empirical_relative_scattering", &means)?;
        save_vec(&out, "noise_per_unit_jacobian", &floors)?;
        save_vec(&out, "radial_bin_statistics", &bins)?;
        save_vec(&out, "held_out_sector_angle_residual_db", &validation)?;
        let prediction: Vec<_> = angles.iter().map(|t| profile.value(*t).unwrap()).collect();
        save_vec(&out, "fitted_relative_scattering", &prediction)?;
        text(&out,"law","The measured noise-subtracted, area-corrected angular mean is the model. Shape-preserving cubic Hermite interpolation in log power passes exactly through measured positive angular bins, without an imposed Hagfors/diffuse shape or smoothing. No extrapolation outside measured angular support. Expected scatter power includes the finite-distance spherical range/Doppler surface-area Jacobian and relative range^-4 factor. Both unresolved branches enter this effective profile.")?;
        text(&out,"limitations","Effective uncalibrated profile: beam gain, polarization, absolute calibration, effective PSF area and cross-branch scattering are not separately identified. This is an initial apparent-envelope model, not an ambiguity inversion or physical roughness estimate. Geometry excludes cross-branch distance <50 km and normalized Doppler-edge coordinate |y|/rho <0.2. Raw angular statistics, including noise subtraction, are retained. Nonpositive noise-subtracted bins cannot anchor a log-positive profile. Unsupported derived model values are NaN, not zero source power: the full-Moon inverse problem must retain an unresolved central-cap nuisance component. Display additionally requires expected signal/noise >=3. Held-out sector residuals include real regional variations and are not independent-pixel error bars. No phase sharpening is implied.")?;
        text(&out,"noise","Coherent noise estimated from receive-supported +20..+80 km beyond the Moon centre, at relative Dopplers -7,-3,0,3,7 Hz. Larger of independent-pulse variance prediction and median coherent power/log(2). Off-Moon interference is included in this empirical floor. The median/log(2) estimate assumes exponential power statistics.")?;
        text(&out,"source","https://ntrs.nasa.gov/api/citations/19700027910/downloads/19700027910.pdf ; https://doi.org/10.1029/2009JE003368 ; https://doi.org/10.1029/2005JE002489")?;
        text(&out, "processing", include_str!("fit-scattering.rs"))?;
        text(
            &out,
            "fitting_implementation",
            include_str!("../scattering.rs"),
        )?;
        drop(out);
        std::fs::rename(tmp, dir.join("scattering-law.h5"))?;
        println!("Saved signed scattering-normalized products; model/noise display support is stored separately");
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
