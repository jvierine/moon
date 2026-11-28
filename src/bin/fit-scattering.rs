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
fn geometry(g: &DiskGrid, ir: usize, jf: usize, b: usize) -> Option<(f64, f64, f64)> {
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
    Some((theta, jac * gain, jac))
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
    for ir in (w.rank() as usize..nr).step_by(w.size() as usize) {
        for b in 0..2 {
            for jf in 0..nf {
                let pi = (b * nr + ir) * nf + jf;
                let p = power[pi];
                if !p.is_finite() {
                    continue;
                }
                let Some((theta, j, _)) = geometry(&g, ir, jf, b) else {
                    continue;
                };
                let bin = (theta.to_degrees().floor() as usize).min(89);
                bins[bin * 4] += p;
                bins[bin * 4 + 1] += j;
                bins[bin * 4 + 2] += 1.;
                bins[bin * 4 + 3] += theta * j;
            }
        }
    }
    let bins = reduce(w, &bins);
    let mut angles = vec![];
    let mut means = vec![];
    let mut floors = vec![];
    for i in 0..90 {
        let a = &bins[i * 4..i * 4 + 4];
        if i >= 2 && i <= 85 && a[2] > 50. {
            angles.push(a[3] / a[1]);
            means.push((a[0] - noise * a[2]) / a[1]);
            floors.push(noise * a[2] / a[1]);
        }
    }
    ensure!(
        angles.len() > 40,
        "insufficient angular scattering coverage"
    );
    let par = fit(&angles, &means, &floors);
    ensure!(
        par.iter().all(|x| x.is_finite()) && par[2] + par[3] > 0.,
        "invalid scattering fit"
    );
    if w.rank() == 0 {
        println!(
            "Effective Hagfors+diffuse fit C={:.6}, p={:.3}, A={:.6e}, D={:.6e}; {} angle bins",
            par[0],
            par[1],
            par[2],
            par[3],
            angles.len()
        );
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
                let s = law(theta, &par) * j;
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
    let signal = reduce(w, &signal);
    let mut signed = reduce(w, &signed);
    let mask = reduce(w, &mask);
    if w.rank() == 0 {
        for i in 0..n {
            if signal[i] == 0. {
                signed[i] = f64::NAN;
            }
        }
        let out = hdf5::File::create(dir.join("scattering-law.h5"))?;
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
        save_vec(&out, "parameters_c_p_a_d_score", &par)?;
        save_vec(
            &out,
            "off_moon_noise_power",
            &[noise, white_noise, empirical_noise],
        )?;
        save_vec(&out, "incidence_angle_rad", &angles)?;
        save_vec(&out, "empirical_relative_scattering", &means)?;
        save_vec(&out, "noise_per_unit_jacobian", &floors)?;
        save_vec(&out, "radial_bin_statistics", &bins)?;
        let prediction: Vec<_> = angles.iter().map(|t| law(*t, &par)).collect();
        save_vec(&out, "fitted_relative_scattering", &prediction)?;
        text(&out,"law","sigma_eff(theta)=A*(cos(theta)^4+C*sin(theta)^2)^(-3/2)+D*cos(theta)^p. Expected scatter power is sigma_eff times the finite-distance spherical range/Doppler surface-area Jacobian and relative range^-4 factor. Both unresolved branch hypotheses enter the pooled empirical radial envelope; this is not an ambiguity inversion.")?;
        text(&out,"limitations","Effective uncalibrated scattering law: antenna gain, polarization, absolute calibration and effective PSF area are not separately identified. The fitted C and p are envelope parameters, not measured surface roughness. Terrain omitted. Fitting excludes projected cross-branch distance <50 km and the outer 20 percent in normalized Doppler-edge coordinate; angular fit 2..85 degrees. Residuals stay signed; display mask requires predicted signal/noise >=3 and interpolation within fitted angles. No phase sharpening is implied.")?;
        text(&out,"noise","Coherent noise estimated from receive-supported +20..+80 km beyond the Moon centre, at relative Dopplers -7,-3,0,3,7 Hz. Larger of independent-pulse variance prediction and median coherent power/log(2). Off-Moon interference is included in this empirical floor. The median/log(2) estimate assumes exponential power statistics.")?;
        text(&out,"source","https://ntrs.nasa.gov/api/citations/19700027910/downloads/19700027910.pdf ; https://doi.org/10.1029/2009JE003368 ; https://doi.org/10.1029/2005JE002489")?;
        text(&out, "processing", include_str!("fit-scattering.rs"))?;
        text(
            &out,
            "fitting_implementation",
            include_str!("../scattering.rs"),
        )?;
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
