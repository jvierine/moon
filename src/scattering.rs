//! Shape-preserving interpolation of the measured effective angular scattering profile.
use anyhow::{ensure, Result};
#[derive(Clone)]
pub struct EmpiricalProfile {
    pub angle: Vec<f64>,
    pub log_power: Vec<f64>,
    derivative: Vec<f64>,
}
impl EmpiricalProfile {
    pub fn new(angle: Vec<f64>, power: Vec<f64>) -> Result<Self> {
        ensure!(
            angle.len() == power.len() && angle.len() >= 3,
            "profile shape"
        );
        ensure!(
            angle.windows(2).all(|p| p[1] > p[0]) && angle.iter().all(|x| x.is_finite()),
            "ordered finite angles"
        );
        ensure!(
            power.iter().all(|p| p.is_finite() && *p > 0.),
            "positive measured profile support"
        );
        let log_power: Vec<_> = power.iter().map(|p| p.ln()).collect();
        let n = angle.len();
        let h: Vec<_> = angle.windows(2).map(|p| p[1] - p[0]).collect();
        let d: Vec<_> = log_power
            .windows(2)
            .zip(&h)
            .map(|(p, h)| (p[1] - p[0]) / h)
            .collect();
        let mut derivative = vec![0.; n];
        for i in 1..n - 1 {
            if d[i - 1] * d[i] > 0. {
                let w1 = 2. * h[i] + h[i - 1];
                let w2 = h[i] + 2. * h[i - 1];
                derivative[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i]);
            }
        }
        let endpoint = |h0: f64, h1: f64, d0: f64, d1: f64| {
            let value = ((2. * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
            if value * d0 <= 0. {
                0.
            } else if d0 * d1 < 0. && value.abs() > 3. * d0.abs() {
                3. * d0
            } else {
                value
            }
        };
        derivative[0] = endpoint(h[0], h[1], d[0], d[1]);
        derivative[n - 1] = endpoint(h[n - 2], h[n - 3], d[n - 2], d[n - 3]);
        Ok(Self {
            angle,
            log_power,
            derivative,
        })
    }
    /// Undefined outside measured angular support: no extrapolated limb or central-cap tail.
    pub fn value(&self, t: f64) -> Option<f64> {
        if !t.is_finite() || t < self.angle[0] || t > *self.angle.last().unwrap() {
            return None;
        }
        let i = self
            .angle
            .partition_point(|x| *x <= t)
            .saturating_sub(1)
            .min(self.angle.len() - 2);
        let h = self.angle[i + 1] - self.angle[i];
        let q = (t - self.angle[i]) / h;
        let y = (2. * q.powi(3) - 3. * q * q + 1.) * self.log_power[i]
            + (q.powi(3) - 2. * q * q + q) * h * self.derivative[i]
            + (-2. * q.powi(3) + 3. * q * q) * self.log_power[i + 1]
            + (q.powi(3) - q * q) * h * self.derivative[i + 1];
        Some(y.exp())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_nodes_and_log_linear_law() {
        let x = vec![0.03, 0.1, 0.2, 0.5, 0.8, 1.1, 1.5];
        let y: Vec<_> = x.iter().map(|t| (-3f64 * t).exp()).collect();
        let m = EmpiricalProfile::new(x.clone(), y.clone()).unwrap();
        for (t, p) in x.iter().zip(y) {
            assert!((m.value(*t).unwrap() / p - 1.).abs() < 1e-12);
        }
        for i in 0..1000 {
            let t = 0.03 + 1.47 * i as f64 / 999.;
            assert!((m.value(t).unwrap() / (-3. * t).exp() - 1.).abs() < 1e-12);
        }
        assert!(m.value(0.).is_none());
        assert!(m.value(1.51).is_none());
    }
    #[test]
    fn preserves_measured_turns_without_overshoot() {
        let x = vec![0., 0.1, 0.3, 0.8, 1.3];
        let y = vec![100., 40., 45., 2., 0.01];
        let m = EmpiricalProfile::new(x.clone(), y.clone()).unwrap();
        for i in 0..x.len() - 1 {
            for k in 0..101 {
                let t = x[i] + (x[i + 1] - x[i]) * k as f64 / 100.;
                let v = m.value(t).unwrap();
                assert!(
                    v >= y[i].min(y[i + 1]) * (1. - 1e-12)
                        && v <= y[i].max(y[i + 1]) * (1. + 1e-12)
                );
            }
        }
    }
}
