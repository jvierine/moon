//! Small, explicitly validated orbit/phase interpolation.
pub fn fit(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    let mut c = vec![0.; n];
    for j in 0..n {
        for (k, v) in y.iter().enumerate() {
            c[j] += 2. / n as f64
                * v
                * (std::f64::consts::PI * (k as f64 + 0.5) / n as f64 * j as f64).cos();
        }
    }
    c[0] *= 0.5;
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
