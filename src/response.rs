//! Stored inverse-filter response with the overview range band limit applied once.
use crate::LIGHT;
use num_complex::Complex64 as C;
pub fn coarse_psf(response: &[f64]) -> (Vec<C>, f64) {
    let n = response.len();
    let m = n * 8;
    let mut out = vec![C::default(); m];
    for i in 0..n {
        let f = i.min(n - i) as f64 * 4e6 / n as f64;
        let cutoff = LIGHT / 4.;
        let w = if f <= 0.9 * cutoff {
            1.
        } else if f >= cutoff {
            0.
        } else {
            0.5 + 0.5 * (std::f64::consts::PI * (f - 0.9 * cutoff) / (0.1 * cutoff)).cos()
        };
        let j = if i <= n / 2 { i } else { m - (n - i) };
        out[j].re = response[i] * w / n as f64;
    }
    rustfft::FftPlanner::new()
        .plan_fft_inverse(m)
        .process(&mut out);
    let gain = out[0].re;
    for x in &mut out {
        *x /= gain;
    }
    (out, gain)
}
pub fn sample(psf: &[C], delay_s: f64) -> C {
    let x = (delay_s * 32e6).rem_euclid(psf.len() as f64);
    let i = x.floor() as usize;
    let a = x - i as f64;
    psf[i] * (1. - a) + psf[(i + 1) % psf.len()] * a
}
