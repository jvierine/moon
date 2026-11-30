//! Summarise simulated point-target responses written by fft-patch-looks --simulate.
//!
//! psf-report PATCH_H5
//! Per look: peak displacement from the true target, half-power widths along the principal
//! axes of the half-power region, and the fraction of the box energy inside that region.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

fn main() -> Result<()> {
    let path = std::env::args().nth(1).ok_or_else(|| anyhow::anyhow!("usage: psf-report PATCH_H5"))?;
    let h = hdf5::File::open(&path)?;
    let ds = h.dataset("simulated_fine_power")?;
    let shape = ds.shape();
    let (looks, w) = (shape[0], shape[1]);
    ensure!(shape[2] == w);
    let p = ds.read_raw::<f64>()?;
    let fine = read_vec(&h, "simulated_fine_spacing_km")?[0] * 1e3;
    let half = (w / 2) as f64;
    println!("look  peak_dx_m  peak_dy_m  major_m  minor_m  major_axis_deg  half_power_energy_frac");
    for k in 0..looks {
        let a = &p[k * w * w..(k + 1) * w * w];
        let (imax, &pmax) = a
            .iter()
            .enumerate()
            .filter(|(_, v)| v.is_finite())
            .max_by(|x, y| x.1.total_cmp(y.1))
            .ok_or_else(|| anyhow::anyhow!("empty look {k}"))?;
        let (px, py) = ((imax % w) as f64, (imax / w) as f64);
        // Second moments of the connected-ish half-power region (all samples above half peak).
        let (mut s, mut sx, mut sy, mut sxx, mut syy, mut sxy, mut total) = (0., 0., 0., 0., 0., 0., 0.);
        for (i, &v) in a.iter().enumerate() {
            if !v.is_finite() {
                continue;
            }
            total += v;
            if v >= 0.5 * pmax {
                let (x, y) = ((i % w) as f64 - px, (i / w) as f64 - py);
                s += v;
                sx += v * x;
                sy += v * y;
                sxx += v * x * x;
                syy += v * y * y;
                sxy += v * x * y;
            }
        }
        let (mx, my) = (sx / s, sy / s);
        let (cxx, cyy, cxy) = (sxx / s - mx * mx, syy / s - my * my, sxy / s - mx * my);
        let tr = 0.5 * (cxx + cyy);
        let d = (0.25 * (cxx - cyy).powi(2) + cxy * cxy).sqrt();
        let (l1, l2) = (tr + d, (tr - d).max(0.));
        let angle = 0.5 * (2. * cxy).atan2(cxx - cyy);
        // A uniform segment of length L has variance L^2/12.
        let width = |l: f64| (12. * l).sqrt() * fine;
        println!(
            "{:4}  {:9.1}  {:9.1}  {:7.1}  {:7.1}  {:14.1}  {:22.3}",
            k + 1,
            (px - half) * fine,
            (py - half) * fine,
            width(l1),
            width(l2),
            angle.to_degrees(),
            s / total
        );
    }
    Ok(())
}
