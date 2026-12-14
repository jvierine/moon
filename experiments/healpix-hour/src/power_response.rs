//! Point-target transfer into the focused sector's Doppler power bins.
use anyhow::{ensure, Result};
use num_complex::Complex64;
use rustfft::FftPlanner;

/// One unit-power source cell, one native output range, one aperture.
/// Supply the complex decoded range response at the actual migration-corrected
/// sample positions, including amplitude corrections and residual carrier phase.
/// Missing pulses stay in their original time slots and receive zero weight.
pub fn doppler_power(
    focused_voltage: &[Complex64],
    present: &[bool],
    group: usize,
    planner: &mut FftPlanner<f64>,
) -> Result<Vec<f64>> {
    let n = focused_voltage.len();
    ensure!(n >= 3 && present.len() == n && (1..=n).contains(&group));
    let mut weight_power = 0.;
    let mut spectrum = Vec::with_capacity(n);
    for (i, (&voltage, &valid)) in focused_voltage.iter().zip(present).enumerate() {
        let weight = if valid {
            0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / (n - 1) as f64).cos()
        } else {
            0.
        };
        weight_power += weight * weight;
        spectrum.push(if valid {
            voltage * weight
        } else {
            Complex64::default()
        });
    }
    ensure!(weight_power > 0., "no weighted pulses");
    planner.plan_fft_forward(n).process(&mut spectrum);
    Ok((0..n / group)
        .map(|bin| {
            (0..group)
                .map(|j| spectrum[(bin * group + j + n.div_ceil(2)) % n].norm_sqr())
                .sum::<f64>()
                / (group as f64 * weight_power)
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn residual_chirp_spreads_power_at_fixed_total_response() {
        let n = 128;
        let mut planner = FftPlanner::new();
        let tone = vec![Complex64::new(1., 0.); n];
        let chirp: Vec<_> = (0..n)
            .map(|i| Complex64::from_polar(1., 0.012 * (i as f64 - 64.).powi(2)))
            .collect();
        let present = vec![true; n];
        let sharp = doppler_power(&tone, &present, 1, &mut planner).unwrap();
        let smeared = doppler_power(&chirp, &present, 1, &mut planner).unwrap();
        assert!((smeared.iter().sum::<f64>() - sharp.iter().sum::<f64>()).abs() < 1e-9);
        assert!(smeared.iter().copied().fold(0., f64::max) < sharp[n / 2] / 4.);
    }
}
