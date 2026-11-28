//! Relative Hagfors-plus-diffuse effective scattering envelope, with additive noise.
//! Amplitudes absorb uncalibrated gain, polarization and effective resolution area.
pub fn shape(theta: f64, c: f64, p: f64) -> [f64; 2] {
    let mu = theta.cos().max(0.);
    [
        (mu.powi(4) + c * theta.sin().powi(2)).powf(-1.5),
        mu.powf(p),
    ]
}
pub fn law(theta: f64, par: &[f64]) -> f64 {
    let s = shape(theta, par[0], par[1]);
    par[2] * s[0] + par[3] * s[1]
}
fn solve(x: &[[f64; 2]], y: &[f64], w: &[f64]) -> [f64; 2] {
    let (mut aa, mut ab, mut bb, mut ay, mut by) = (0., 0., 0., 0., 0.);
    for ((x, y), w) in x.iter().zip(y).zip(w) {
        aa += w * x[0] * x[0];
        ab += w * x[0] * x[1];
        bb += w * x[1] * x[1];
        ay += w * x[0] * y;
        by += w * x[1] * y;
    }
    let mut candidates = vec![
        [0., 0.],
        [if aa > 0. { (ay / aa).max(0.) } else { 0. }, 0.],
        [0., if bb > 0. { (by / bb).max(0.) } else { 0. }],
    ];
    let det = aa * bb - ab * ab;
    if det > 0. {
        let a = (ay * bb - by * ab) / det;
        let b = (by * aa - ay * ab) / det;
        if a >= 0. && b >= 0. {
            candidates.push([a, b]);
        }
    }
    candidates
        .into_iter()
        .min_by(|a, b| {
            let score = |p: &[f64; 2]| {
                x.iter()
                    .zip(y)
                    .zip(w)
                    .map(|((x, y), w)| w * (y - x[0] * p[0] - x[1] * p[1]).powi(2))
                    .sum::<f64>()
            };
            score(a).total_cmp(&score(b))
        })
        .unwrap()
}
/// Per-angle empirical mean and equivalent additive noise, in the same relative units.
pub fn fit(theta: &[f64], signal: &[f64], noise: &[f64]) -> Vec<f64> {
    let mut cs: Vec<_> = (0..41)
        .map(|i| (10f64.ln() + i as f64 / 40. * 1000f64.ln()).exp())
        .collect();
    cs.push(95.);
    let mut best = vec![0.; 5];
    let mut best_score = f64::INFINITY;
    for c in cs {
        for pi in 0..36 {
            let p = 0.5 + 0.1 * pi as f64;
            let x: Vec<_> = theta.iter().map(|t| shape(*t, c, p)).collect();
            let peak = signal.iter().copied().fold(0f64, f64::max).max(1e-30);
            let mut amp = [peak, peak * 0.01];
            for _ in 0..16 {
                let w: Vec<_> = x
                    .iter()
                    .zip(noise)
                    .map(|(x, n)| 1. / (n + amp[0] * x[0] + amp[1] * x[1]).max(1e-30).powi(2))
                    .collect();
                amp = solve(&x, signal, &w);
            }
            let score: f64 = x
                .iter()
                .zip(signal)
                .zip(noise)
                .map(|((x, y), n)| {
                    let mu = (n + amp[0] * x[0] + amp[1] * x[1]).max(1e-30);
                    mu.ln() + (y + n).max(0.) / mu
                })
                .sum();
            if score < best_score {
                best_score = score;
                best = vec![c, p, amp[0], amp[1], score];
            }
        }
    }
    best
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn recovers_mixed_law_with_additive_noise() {
        let t: Vec<_> = (3..86).map(|v| (v as f64).to_radians()).collect();
        let truth = [95., 1.5, 7., 0.002];
        let y: Vec<_> = t.iter().map(|t| law(*t, &truth)).collect();
        let n: Vec<_> = t.iter().map(|t| 0.0002 * (1. + t.sin())).collect();
        let p = fit(&t, &y, &n);
        assert!((p[0] - 95.).abs() < 1e-8, "{p:?}");
        assert!((p[1] - 1.5).abs() < 1e-8, "{p:?}");
        assert!((p[2] / 7. - 1.).abs() < 1e-6);
        assert!((p[3] / 0.002 - 1.).abs() < 1e-6);
    }
}
