//! Regularized complex waveform inversion; the response and noise gain are retained.
use crate::{reference, Header};
use anyhow::{ensure, Result};
use num_complex::Complex64 as C;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;
pub struct Inverse {
    n: usize,
    m: usize,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
    pub kernel: Vec<C>,
    pub response: Vec<f64>,
    pub regularization: f64,
    pub fs: f64,
}
impl Inverse {
    pub fn new(h: &Header) -> Result<Self> {
        ensure!(
            h.fs == 4e6 && h.bandwidth()? == 4e6 && h.pulse_us == 2000.,
            "unsupported full-bandwidth inversion"
        );
        let r = reference(h)?;
        let n = (h.ns + r.len() - 1).next_power_of_two();
        let m = n * 2;
        let mut p = FftPlanner::new();
        let forward = p.plan_fft_forward(n);
        let inverse = p.plan_fft_inverse(m);
        let mut spectrum = vec![C::default(); n];
        spectrum[..r.len()].copy_from_slice(&r);
        forward.process(&mut spectrum);
        let mut sorted: Vec<_> = spectrum.iter().map(|v| v.norm_sqr()).collect();
        sorted.sort_by(f64::total_cmp);
        let regularization = sorted[n / 2] * 0.01;
        let mut kernel = vec![C::default(); n];
        let mut response = vec![0.; n];
        for i in 0..n {
            let f = i.min(n - i) as f64 * h.fs / n as f64;
            let cutoff = h.fs / 2.;
            let window = if f <= cutoff * 0.9 {
                1.
            } else {
                0.5 + 0.5 * (std::f64::consts::PI * (f - cutoff * 0.9) / (cutoff * 0.1)).cos()
            };
            let den = spectrum[i].norm_sqr() + regularization;
            kernel[i] = spectrum[i].conj() * (window / den / n as f64);
            response[i] = spectrum[i].norm_sqr() / den * window;
        }
        Ok(Self {
            n,
            m,
            forward,
            inverse,
            kernel,
            response,
            regularization,
            fs: h.fs,
        })
    }
    pub fn apply_coarse(&self, x: &[C]) -> Result<(Vec<C>, f64)> {
        let bandwidth = crate::LIGHT / 2.;
        let m = ((self.n as f64 * 4. * bandwidth / self.fs).ceil() as usize)
            .next_power_of_two()
            .min(self.n);
        let mut z = vec![C::default(); self.n];
        z[..x.len()].copy_from_slice(x);
        self.forward.process(&mut z);
        let mut out = vec![C::default(); m];
        for j in 0..m {
            let (i, f) = if j <= m / 2 {
                (j, j as f64 * self.fs / self.n as f64)
            } else {
                (self.n - (m - j), (m - j) as f64 * self.fs / self.n as f64)
            };
            let cutoff = bandwidth / 2.;
            let w = if f <= cutoff * 0.9 {
                1.
            } else if f >= cutoff {
                0.
            } else {
                0.5 + 0.5 * (std::f64::consts::PI * (f - cutoff * 0.9) / (cutoff * 0.1)).cos()
            };
            out[j] = z[i] * self.kernel[i] * w;
        }
        FftPlanner::new().plan_fft_inverse(m).process(&mut out);
        Ok((out, self.fs * m as f64 / self.n as f64))
    }
    pub fn apply(&self, x: &[C]) -> Result<Vec<C>> {
        ensure!(x.len() <= self.n, "FFT input layout changed");
        let mut z = vec![C::default(); self.n];
        z[..x.len()].copy_from_slice(x);
        self.forward.process(&mut z);
        let mut out = vec![C::default(); self.m];
        for i in 0..self.n / 2 {
            out[i] = z[i] * self.kernel[i];
        }
        for i in 1..=self.n / 2 {
            out[self.m - i] = z[self.n - i] * self.kernel[self.n - i];
        }
        self.inverse.process(&mut out);
        Ok(out)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn regularized_inverse_recovers_delay_and_phase() {
        let h = Header {
            utc: 0.,
            ns: 20000,
            fs: 4e6,
            wave: 0,
            bw: 1,
            freq: 440e6,
            front_us: 0.,
            ipp_us: 62000.,
            pulse_us: 2000.,
            az: 0.,
            el: 0.,
            code_us: 1999.,
        };
        let r = reference(&h).unwrap();
        let mut x = vec![C::default(); h.ns];
        let ph = C::from_polar(1., 0.7);
        for (i, v) in r.iter().enumerate() {
            x[3000 + i] = *v * ph;
        }
        let inv = Inverse::new(&h).unwrap();
        let y = inv.apply(&x).unwrap();
        let peak = (0..y.len())
            .max_by(|a, b| y[*a].norm_sqr().total_cmp(&y[*b].norm_sqr()))
            .unwrap();
        assert_eq!(peak, 6000);
        assert!((y[peak] / ph).im.abs() < 1e-10);
        assert!((0.85..1.).contains(&y[peak].norm()));
        let (coarse, fs) = inv.apply_coarse(&x).unwrap();
        let expected = (3000. * fs / h.fs).round() as usize;
        let found = (0..coarse.len())
            .max_by(|a, b| coarse[*a].norm_sqr().total_cmp(&coarse[*b].norm_sqr()))
            .unwrap();
        assert_eq!(found, expected);
        assert!((coarse[expected] / ph).im.abs() < 1e-10);
        assert!((0.02..0.05).contains(&coarse[expected].norm()));
    }
}
