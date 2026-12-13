//! Absolute bistatic power calibration. All gains and transfer factors are linear.
use anyhow::{ensure, Result};

#[derive(Debug, Clone, Copy)]
pub struct RadarLink {
    /// Watts delivered to the transmitting antenna during the pulse.
    pub transmit_w: f64,
    pub transmit_gain: f64,
    pub receive_gain: f64,
    pub wavelength_m: f64,
    pub transmit_range_m: f64,
    pub receive_range_m: f64,
    /// Fraction of incident power retained after accounted propagation losses.
    pub transmission: f64,
}

impl RadarLink {
    /// Cross section for a signed power estimate referred to the receiver input.
    /// Undo processor gain using a calibrated injection or equivalent measured
    /// transfer function before using this conversion.
    pub fn cross_section_m2(self, excess_receive_w: f64) -> Result<f64> {
        let factors = [
            self.transmit_w,
            self.transmit_gain,
            self.receive_gain,
            self.wavelength_m,
            self.transmit_range_m,
            self.receive_range_m,
            self.transmission,
        ];
        ensure!(factors.iter().all(|&v| v.is_finite() && v > 0.));
        ensure!(self.transmission <= 1. && excess_receive_w.is_finite());
        let response = self.transmit_w
            * self.transmit_gain
            * self.receive_gain
            * self.wavelength_m.powi(2)
            * self.transmission
            / ((4. * std::f64::consts::PI).powi(3)
                * self.transmit_range_m.powi(2)
                * self.receive_range_m.powi(2));
        ensure!(response.is_finite() && response > 0.);
        let sigma = excess_receive_w / response;
        ensure!(sigma.is_finite());
        Ok(sigma)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cross_section_scales_with_both_paths_and_preserves_negative_estimates() {
        let mut link = RadarLink {
            transmit_w: 1e6,
            transmit_gain: 10000.,
            receive_gain: 80000.,
            wavelength_m: 0.7,
            transmit_range_m: 370e6,
            receive_range_m: 380e6,
            transmission: 0.8,
        };
        let sigma = link.cross_section_m2(2e-17).unwrap();
        assert_eq!(link.cross_section_m2(-2e-17).unwrap(), -sigma);
        link.receive_range_m *= 2.;
        assert_eq!(link.cross_section_m2(2e-17).unwrap(), 4. * sigma);
        link.receive_gain = 0.;
        assert!(link.cross_section_m2(2e-17).is_err());
    }
}
