//! Smooth empirical angular law, fitted with a Huber loss and curvature penalty.
fn median(mut x: Vec<f64>) -> f64 {
    x.sort_by(f64::total_cmp);
    x[x.len() / 2]
}
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for k in 0..n {
        for i in k + 1..n {
            let q = a[i][k] / a[k][k];
            for j in k + 1..n {
                a[i][j] -= q * a[k][j];
            }
            b[i] -= q * b[k];
        }
    }
    let mut x = vec![0.; n];
    for k in (0..n).rev() {
        x[k] = (b[k] - (k + 1..n).map(|j| a[k][j] * x[j]).sum::<f64>()) / a[k][k];
    }
    x
}
pub fn law(theta: f64, db: &[f64]) -> f64 {
    let t = theta.clamp(0., 90.);
    let v = if t < 3.5 {
        let y = db[3];
        let slope = (db[4] - db[2]) / 2.;
        y + slope * (t * t - 3.5f64.powi(2)) / 7.
    } else {
        let q = t - 0.5;
        let i = (q.floor() as usize).min(db.len() - 2);
        let f = q - i as f64;
        let m0 = if i == 0 {
            db[1] - db[0]
        } else {
            (db[i + 1] - db[i - 1]) / 2.
        };
        let m1 = if i + 2 == db.len() {
            db[i + 1] - db[i]
        } else {
            (db[i + 2] - db[i]) / 2.
        };
        (2. * f.powi(3) - 3. * f * f + 1.) * db[i]
            + (f.powi(3) - 2. * f * f + f) * m0
            + (-2. * f.powi(3) + 3. * f * f) * db[i + 1]
            + (f.powi(3) - f * f) * m1
    };
    10f64.powf(v / 10.)
}
pub fn weights(angle: &[f64], signal: &[f64], db: &[f64]) -> Vec<f64> {
    let residual: Vec<_> = angle
        .iter()
        .zip(signal)
        .filter(|(a, s)| **a >= 3. && **s > 0.)
        .map(|(a, s)| 10. * (law(*a, db) / s).log10())
        .collect();
    let centre = median(residual.clone());
    let scale = (1.4826 * median(residual.iter().map(|r| (r - centre).abs()).collect())).max(0.2);
    angle
        .iter()
        .zip(signal)
        .map(|(a, s)| {
            if *a >= 3. && *s > 0. {
                let r = (10. * (law(*a, db) / s).log10()).abs();
                (1.5 * scale / r.max(1e-20)).min(1.)
            } else {
                0.
            }
        })
        .collect()
}
pub fn fit(angle: &[f64], signal: &[f64]) -> (Vec<f64>, f64) {
    fit_with_penalty(angle, signal, 100.)
}

pub fn fit_with_penalty(angle: &[f64], signal: &[f64], lambda: f64) -> (Vec<f64>, f64) {
    fit_with_curvature_weights(angle, signal, |_| lambda)
}

pub fn fit_with_curvature_weights(
    angle: &[f64],
    signal: &[f64],
    penalty: impl Fn(usize) -> f64,
) -> (Vec<f64>, f64) {
    let n = signal.len();
    let y: Vec<_> = signal
        .iter()
        .map(|v| if *v > 0. { 10. * v.log10() } else { 0. })
        .collect();
    let mut w: Vec<_> = angle
        .iter()
        .zip(signal)
        .map(|(a, s)| if *a >= 3. && *s > 0. { 1. } else { 0. })
        .collect();
    let mut f = y.clone();
    for _ in 0..40 {
        let mut a = vec![vec![0.; n]; n];
        let mut b = vec![0.; n];
        for i in 0..n {
            a[i][i] = w[i] + 1e-9;
            b[i] = w[i] * y[i];
        }
        for i in 1..n - 1 {
            let inds = [i - 1, i, i + 1];
            let ds = [1., -2., 1.];
            for j in 0..3 {
                for k in 0..3 {
                    a[inds[j]][inds[k]] += penalty(i) * ds[j] * ds[k];
                }
            }
        }
        let next = solve(a, b);
        let change = next
            .iter()
            .zip(&f)
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);
        f = next;
        w = weights(angle, signal, &f);
        if change < 1e-6 {
            break;
        }
    }
    let mut s = 0.;
    let mut n = 0.;
    for (i, &v) in signal.iter().enumerate() {
        if angle[i] >= 3. && v > 0. {
            let r = 10. * (law(angle[i], &f) / v).log10();
            s += w[i] * r * r;
            n += w[i];
        }
    }
    (f, (s / n).sqrt())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn robust_smooth_rejects_bright_feature() {
        let a: Vec<_> = (0..90).map(|i| i as f64 + 0.5).collect();
        let mut s: Vec<_> = a
            .iter()
            .map(|t| 10f64.powf((30. - t * 0.25) / 10.))
            .collect();
        s[40] *= 100.;
        let (f, _) = fit(&a, &s);
        let w = weights(&a, &s, &f);
        assert!(w[40] < 0.05);
        assert!((10. * law(45., &f).log10() - 18.75).abs() < 0.2);
    }
}

/// Complete only unmeasured end bins for pulse weighting. Preserve the fitted dB
/// values, flatten the slope at normal incidence, and continue the last secant at the limb.
pub fn complete_end_bins(db: &mut [f64]) -> anyhow::Result<()> {
    anyhow::ensure!(db.len() == 90, "expected one-degree angular bins");
    let first = db
        .iter()
        .position(|v| v.is_finite())
        .ok_or_else(|| anyhow::anyhow!("empty law"))?;
    let last = db.iter().rposition(|v| v.is_finite()).unwrap();
    anyhow::ensure!(
        last >= first + 2 && db[first..=last].iter().all(|v| v.is_finite()),
        "interior gap in scattering law"
    );
    let centre = first as f64 + 0.5;
    let slope = (db[first + 1] - db[first]) / (2. * centre + 1.);
    for i in 0..first {
        db[i] = db[first] + slope * ((i as f64 + 0.5).powi(2) - centre.powi(2));
    }
    let edge_slope = db[last] - db[last - 1];
    for i in last + 1..db.len() {
        db[i] = db[last] + edge_slope * (i - last) as f64;
    }
    anyhow::ensure!(
        (0..=9000).all(|i| {
            let s = law(i as f64 / 100., db);
            s.is_finite() && s > 0.
        }),
        "nonfinite angular voltage weight"
    );
    Ok(())
}
#[cfg(test)]
mod endpoints {
    #[test]
    fn finite_curve_and_unchanged_measured_bins() {
        let mut table: Vec<_> = (0..90)
            .map(|i| 25. - 0.003 * (i as f64 + 0.5).powi(2))
            .collect();
        let original = table.clone();
        table[..3].fill(f64::NAN);
        table[89] = f64::NAN;
        super::complete_end_bins(&mut table).unwrap();
        assert_eq!(table[3..89], original[3..89]);
        for t in [0., 1., 3.5, 87.5, 88.5, 89.5, 90.] {
            assert!(super::law(t, &table).is_finite());
        }
        table[24] = f64::NAN;
        assert!(super::complete_end_bins(&mut table).is_err());
    }
}
