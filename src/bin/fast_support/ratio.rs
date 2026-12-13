// Centred interior samples of a 5-point Hann. Operate on the native equal-area
// grid, so the kernel crosses tile edges and stays isotropic at the pole.
pub fn pair(o: &[f32], s: &[f32], w: usize, i: usize) -> (f32, f32) {
    let missing = (f32::NAN, f32::NAN);
    if !o[i].is_finite() || !s[i].is_finite() {
        return missing;
    }
    let (x, y, h) = (i % w, i / w, o.len() / w);
    for r in [1usize, 3] {
        let (mut a, mut b, mut m, mut n, mut total) = (0., 0., 0., 0., 0.);
        let weight = |d: usize| {
            if r == 1 {
                [1., 0.5][d]
            } else {
                [1., 0.8535533905932737, 0.5, 0.1464466094067262][d]
            }
        };
        for j in y.saturating_sub(r)..=(y + r).min(h - 1) {
            for k in x.saturating_sub(r)..=(x + r).min(w - 1) {
                let p = j * w + k;
                let (u, v) = (o[p] as f64, s[p] as f64);
                if u.is_finite() && v.is_finite() {
                    let t = weight(j.abs_diff(y)) * weight(k.abs_diff(x));
                    a += u * t;
                    b += v * t;
                    m += u.abs() * t;
                    n += v.abs() * t;
                    total += t;
                }
            }
        }
        // Strong positive/negative cancellation in either channel makes a ratio
        // unstable. Retry with wider common support. This is not an SNR estimate.
        if total >= if r == 1 { 2. } else { 8. } && a > 0.5 * m && b > 0.5 * n {
            return ((a / total) as f32, (b / total) as f32);
        }
    }
    missing
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_centered() {
        let mut o = [1.; 49];
        let s = [2.; 49];
        o[24] = -0.5;
        assert_eq!(pair(&o, &s, 7, 24), (0.625, 2.));
        assert_eq!(pair(&o, &s, 7, 23), pair(&o, &s, 7, 25));
        assert!(pair(&o, &[0.; 49], 7, 24).1.is_nan());
        o[24] = f32::NAN;
        assert!(pair(&o, &s, 7, 24).0.is_nan());
    }
}
