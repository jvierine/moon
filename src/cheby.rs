//! Small, explicitly validated orbit/phase interpolation.
pub fn fit(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    let offset = y[0];
    let mut c = vec![0.; n];
    for j in 0..n {
        for (k, v) in y.iter().enumerate() {
            c[j] += 2. / n as f64
                * (v - offset)
                * (std::f64::consts::PI * (k as f64 + 0.5) / n as f64 * j as f64).cos();
        }
    }
    c[0] *= 0.5;
    c[0] += offset;
    c
}
pub fn eval(c: &[f64], x: f64) -> f64 {
    let (mut a, mut b) = (0., 0.);
    for j in (1..c.len()).rev() {
        let v = 2. * x * a - b + c[j];
        b = a;
        a = v;
    }
    x * a - b + c[0]
}
pub fn nodes(n: usize) -> Vec<f64> {
    (0..n)
        .map(|k| (std::f64::consts::PI * (k as f64 + 0.5) / n as f64).cos())
        .collect()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn polynomial_holdout() {
        let n = nodes(13);
        let c = fit(&n
            .iter()
            .map(|x| 1.3 + 0.6 * x + 0.1 * x.powi(4))
            .collect::<Vec<_>>());
        for x in [-0.9, 0., 0.123, 1.] {
            assert!((eval(&c, x) - (1.3 + 0.6 * x + 0.1 * x.powi(4))).abs() < 1e-14);
        }
    }
}

/// Reuse the fixed cosine transform instead of recomputing trigonometry per pixel.
pub struct FitMatrix {
    n: usize,
    weights: Vec<f64>,
}
impl FitMatrix {
    pub fn new(n: usize) -> Self {
        let mut weights = vec![0.; n * n];
        for j in 0..n {
            for k in 0..n {
                weights[j * n + k] = 2. / n as f64
                    * (std::f64::consts::PI * (k as f64 + 0.5) / n as f64 * j as f64).cos()
                    * if j == 0 { 0.5 } else { 1. };
            }
        }
        Self { n, weights }
    }
    pub fn apply(&self, y: &[f64]) -> Vec<f64> {
        assert_eq!(y.len(), self.n);
        let offset = y[0];
        let mut out: Vec<_> = self
            .weights
            .chunks_exact(self.n)
            .map(|w| w.iter().zip(y).map(|(w, y)| w * (y - offset)).sum())
            .collect();
        out[0] += offset;
        out
    }
}
#[cfg(test)]
mod matrix_tests {
    use super::*;
    #[test]
    fn transform_agrees_with_reference_at_lunar_delay_scales() {
        for n in [7, 13] {
            let y: Vec<_> = nodes(n)
                .iter()
                .map(|x| 0.01 + 2e-6 * x + 1e-7 * x * x + 1e-10 * x.powi(6))
                .collect();
            let a = fit(&y);
            let b = FitMatrix::new(n).apply(&y);
            for q in [-1., -0.7, 0., 0.3, 1.] {
                assert!((eval(&a, q) - eval(&b, q)).abs() < 2e-17);
            }
        }
    }
}
