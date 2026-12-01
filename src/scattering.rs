//! Shape-preserving interpolation of the measured effective angular scattering profile.
use anyhow::{ensure, Result};
#[derive(Clone)]
pub struct EmpiricalProfile {
    pub angle: Vec<f64>,
    pub log_power: Vec<f64>,
    derivative: Vec<f64>,
}
impl EmpiricalProfile {
    pub fn from_product(h: &hdf5::File) -> Result<Self> {
        let x = crate::read_vec(h, "incidence_angle_rad")?;
        if h.link_exists("model_relative_scattering") {
            Self::new(x, crate::read_vec(h, "model_relative_scattering")?)
        } else {
            Self::slightly_smoothed(x, crate::read_vec(h, "empirical_relative_scattering")?)
        }
    }
    pub fn slightly_smoothed(angle: Vec<f64>, power: Vec<f64>) -> Result<Self> {
        Self::penalized_log_fit(angle, power, 0.25, 0.35)
    }
    /// Smooth empirical trend, retaining measured endpoints and limb support.
    pub fn smooth_fit(angle: Vec<f64>, power: Vec<f64>) -> Result<Self> {
        Self::penalized_log_fit(angle, power, 64., f64::INFINITY)
    }
    fn penalized_log_fit(
        angle: Vec<f64>,
        power: Vec<f64>,
        mut lambda: f64,
        maximum_change_db: f64,
    ) -> Result<Self> {
        let measured = Self::new(angle.clone(), power.clone())?;
        let n = angle.len();

        loop {
            let mut a = vec![vec![0.; n]; n];
            let mut b = vec![0.; n];
            for i in 0..n {
                let w = if i < 2 || i >= n - 2 { 1000. } else { 1. };
                a[i][i] = w;
                b[i] = w * measured.log_power[i];
            }
            for j in 1..n - 1 {
                let h0 = (angle[j] - angle[j - 1]).to_degrees();
                let h1 = (angle[j + 1] - angle[j]).to_degrees();
                let d = [
                    2. / (h0 * (h0 + h1)),
                    -2. / (h0 * h1),
                    2. / (h1 * (h0 + h1)),
                ];
                for u in 0..3 {
                    for v in 0..3 {
                        a[j + u - 1][j + v - 1] += lambda * d[u] * d[v];
                    }
                }
            }
            // Cholesky factorization of the positive-definite local-curvature penalty.
            for i in 0..n {
                for j in 0..=i {
                    let s: f64 = (0..j).map(|k| a[i][k] * a[j][k]).sum();
                    a[i][j] = if i == j {
                        (a[i][i] - s).sqrt()
                    } else {
                        (a[i][j] - s) / a[j][j]
                    };
                }
            }
            let mut z = vec![0.; n];
            for i in 0..n {
                z[i] = (b[i] - (0..i).map(|j| a[i][j] * z[j]).sum::<f64>()) / a[i][i];
            }
            for i in (0..n).rev() {
                z[i] = (z[i] - (i + 1..n).map(|j| a[j][i] * z[j]).sum::<f64>()) / a[i][i];
            }
            let change = z
                .iter()
                .zip(&measured.log_power)
                .map(|(a, b)| (a - b).abs() * 10. / 10f64.ln())
                .fold(0f64, f64::max);
            if change <= maximum_change_db || lambda < 1e-5 {
                return Self::new(angle, z.iter().map(|v| v.exp()).collect());
            }
            lambda *= 0.5;
        }
    }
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
    fn smooth_fit_removes_short_scale_noise_but_preserves_broad_trend() {
        let x: Vec<_> = (0..90).map(|i| (i as f64 + 0.5).to_radians()).collect();
        let trend: Vec<_> = (0..90)
            .map(|i| -0.035 * i as f64 - 0.0003 * (i as f64 - 65.).max(0.).powi(2))
            .collect();
        let noisy: Vec<_> = trend
            .iter()
            .enumerate()
            .map(|(i, v)| v + 0.05 * (std::f64::consts::TAU * i as f64 / 3.).sin())
            .collect();
        let m = EmpiricalProfile::smooth_fit(x, noisy.iter().map(|v| v.exp()).collect()).unwrap();
        let rms = |v: &[f64]| {
            (v[10..80]
                .iter()
                .zip(&trend[10..80])
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                / 70.)
                .sqrt()
        };
        assert!(rms(&m.log_power) < 0.15 * rms(&noisy));
        assert!(m.log_power.iter().all(|v| v.is_finite()));
        // Endpoint change remains below about 0.04 dB.
        assert!((m.log_power[89] - noisy[89]).abs() < 0.01);
    }
    #[test]
    fn light_smoothing_preserves_tail_and_reduces_small_wiggles() {
        let x: Vec<_> = (0..90).map(|i| (i as f64 + 0.5).to_radians()).collect();
        let p: Vec<_> = (0..90)
            .map(|i| (-0.03 * i as f64 + 0.025 * if i % 2 == 0 { 1. } else { -1. }).exp())
            .collect();
        let model = EmpiricalProfile::slightly_smoothed(x, p.clone()).unwrap();
        let rough = |v: &[f64]| {
            v.windows(3)
                .map(|p| (p[0] - 2. * p[1] + p[2]).powi(2))
                .sum::<f64>()
        };
        let original: Vec<_> = p.iter().map(|v| v.ln()).collect();
        assert!(rough(&model.log_power) < rough(&original) * 0.5);
        for i in [0, 1, 88, 89] {
            assert!((model.log_power[i] - original[i]).abs() < 0.001);
        }
        assert!(model
            .log_power
            .iter()
            .zip(original)
            .all(|(a, b)| (a - b).abs() * 10. / 10f64.ln() <= 0.35));
    }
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
