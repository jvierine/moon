//! Band-limited matched filtering and smooth fractional range samples.
use crate::{reference, Header, LIGHT};
use anyhow::{ensure, Result};
use num_complex::Complex64 as C;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;
pub struct Compressor {
    n: usize,
    m: usize,
    fs: f64,
    nref: usize,
    kernel: Vec<C>,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
    sinc: Sinc,
}
pub struct Compressed {
    pub samples: Vec<C>,
    pub fs: f64,
    pub nref: usize,
    pub input_fs: f64,
}
impl Compressor {
    pub fn new(h: &Header) -> Result<Self> {
        let r = reference(h)?;
        let n = (h.ns + r.len() - 1).next_power_of_two();
        let bandwidth = LIGHT / 2.;
        let m = ((n as f64 * 4. * bandwidth / h.fs).ceil() as usize)
            .next_power_of_two()
            .min(n);
        let mut plan = FftPlanner::new();
        let forward = plan.plan_fft_forward(n);
        let inverse = plan.plan_fft_inverse(m);
        let mut kernel = vec![C::default(); n];
        for (i, v) in r.iter().rev().enumerate() {
            kernel[i] = v.conj()
        }
        forward.process(&mut kernel);
        let cutoff = bandwidth / 2.;
        for (i, v) in kernel.iter_mut().enumerate() {
            let freq = (i.min(n - i)) as f64 * h.fs / n as f64;
            let w = if freq <= 0.9 * cutoff {
                1.
            } else if freq >= cutoff {
                0.
            } else {
                0.5 + 0.5 * (std::f64::consts::PI * (freq - 0.9 * cutoff) / (0.1 * cutoff)).cos()
            };
            *v *= w / (n * r.len()) as f64;
        }
        Ok(Self {
            n,
            m,
            fs: h.fs,
            nref: r.len(),
            kernel,
            forward,
            inverse,
            sinc: Sinc::new(),
        })
    }
    pub fn compress(&self, x: &[C]) -> Result<Compressed> {
        ensure!(x.len() + self.nref - 1 <= self.n, "changed input layout");
        let mut full = vec![C::default(); self.n];
        full[..x.len()].copy_from_slice(x);
        self.forward.process(&mut full);
        let mut out = vec![C::default(); self.m];
        for i in 0..self.m / 2 {
            out[i] = full[i] * self.kernel[i];
        }
        for i in 1..=self.m / 2 {
            out[self.m - i] = full[self.n - i] * self.kernel[self.n - i];
        }
        self.inverse.process(&mut out);
        Ok(Compressed {
            samples: out,
            fs: self.fs * self.m as f64 / self.n as f64,
            nref: self.nref,
            input_fs: self.fs,
        })
    }
    pub fn sample(&self, y: &Compressed, input_sample: f64) -> C {
        let position = (input_sample + (y.nref - 1) as f64) * y.fs / y.input_fs;
        self.sinc.at(&y.samples, position)
    }
}
const TAPS: usize = 64;
const PHASES: usize = 4096;
pub struct Sinc {
    weights: Vec<f64>,
}
fn i0(x: f64) -> f64 {
    let mut term = 1.;
    let mut sum = 1.;
    for k in 1..60 {
        term *= x * x / (4. * (k * k) as f64);
        sum += term;
        if term < sum * 1e-16 {
            break;
        }
    }
    sum
}
impl Sinc {
    pub fn new() -> Self {
        let mut weights = vec![0.; (PHASES + 1) * TAPS];
        let beta = 12.;
        let denom = i0(beta);
        for phase in 0..=PHASES {
            let frac = phase as f64 / PHASES as f64;
            let mut sum = 0.;
            for j in 0..TAPS {
                let delta = j as f64 - 31. - frac;
                let s = if delta.abs() < 1e-12 {
                    1.
                } else {
                    (std::f64::consts::PI * delta).sin() / (std::f64::consts::PI * delta)
                };
                let window = i0(beta * (1. - (delta / 32.).powi(2)).max(0.).sqrt()) / denom;
                weights[phase * TAPS + j] = s * window;
                sum += s * window;
            }
            for j in 0..TAPS {
                weights[phase * TAPS + j] /= sum;
            }
        }
        Self { weights }
    }
    pub fn at(&self, x: &[C], position: f64) -> C {
        let index = position.floor() as i64;
        let phase = (position - index as f64) * PHASES as f64;
        let a = (phase.floor() as usize).min(PHASES - 1);
        let frac = phase - a as f64;
        let mut out = C::default();
        for j in 0..TAPS {
            let i = index + j as i64 - 31;
            if i >= 0 && (i as usize) < x.len() {
                let w = self.weights[a * TAPS + j] * (1. - frac)
                    + self.weights[(a + 1) * TAPS + j] * frac;
                out += x[i as usize] * w;
            }
        }
        out
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fractional_boundary_is_phase_continuous() {
        let s = Sinc::new();
        let frequency = 0.07;
        let x: Vec<_> = (0..256)
            .map(|i| C::from_polar(1., 2. * std::f64::consts::PI * frequency * i as f64))
            .collect();
        let mut max_error = 0f64;
        for k in 0..2001 {
            let p = 100. + k as f64 / 1000.;
            let expected = C::from_polar(1., 2. * std::f64::consts::PI * frequency * p);
            max_error = max_error.max((s.at(&x, p) - expected).norm());
        }
        assert!(
            max_error < 3e-6,
            "fractional phase/amplitude error {max_error}"
        );
        let jump = (s.at(&x, 101. + 1e-8) - s.at(&x, 101. - 1e-8)).norm();
        assert!(jump < 1e-7, "sample boundary jump {jump}");
    }
    #[test]
    fn dc_amplitude_does_not_modulate() {
        let s = Sinc::new();
        let x = vec![C::new(1., -2.); 256];
        for k in 0..1000 {
            assert!((s.at(&x, 100. + k as f64 / 1000.) - x[0]).norm() < 1e-12);
        }
    }
}

/// Short reconstruction kernel only for data band-limited to <=0.25 cycles/sample.
/// Complex accumulation stays f64. The native/high-bandwidth 64-tap path is retained.
pub struct LowbandSinc16 {
    weights: Vec<f64>,
}
impl LowbandSinc16 {
    pub fn new() -> Self {
        let mut weights = vec![0.; (PHASES + 1) * 16];
        let beta = 8.6;
        let denom = i0(beta);
        for phase in 0..=PHASES {
            let frac = phase as f64 / PHASES as f64;
            let mut sum = 0.;
            for j in 0..16 {
                let delta = j as f64 - 7. - frac;
                let s = if delta.abs() < 1e-12 {
                    1.
                } else {
                    (std::f64::consts::PI * delta).sin() / (std::f64::consts::PI * delta)
                };
                let w = i0(beta * (1. - (delta / 8.).powi(2)).max(0.).sqrt()) / denom;
                weights[phase * 16 + j] = s * w;
                sum += s * w;
            }
            for j in 0..16 {
                weights[phase * 16 + j] /= sum;
            }
        }
        Self { weights }
    }
    pub fn at(&self, x: &[C], position: f64) -> C {
        let index = position.floor() as i64;
        let phase = (position - index as f64) * PHASES as f64;
        let a = (phase.floor() as usize).min(PHASES - 1);
        let frac = phase - a as f64;
        let wa = &self.weights[a * 16..a * 16 + 16];
        let wb = &self.weights[(a + 1) * 16..(a + 2) * 16];
        let mut sum = [C::default(); 4];
        let start = index - 7;
        if start >= 0 && start as usize + 16 <= x.len() {
            let values = &x[start as usize..start as usize + 16];
            for j in 0..16 {
                sum[j % 4] += values[j] * (wa[j] * (1. - frac) + wb[j] * frac);
            }
        } else {
            for j in 0..16 {
                let i = start + j as i64;
                if i >= 0 && (i as usize) < x.len() {
                    sum[j % 4] += x[i as usize] * (wa[j] * (1. - frac) + wb[j] * frac);
                }
            }
        }
        (sum[0] + sum[1]) + (sum[2] + sum[3])
    }
}
#[cfg(test)]
mod lowband_tests {
    use super::*;
    #[test]
    fn independent_bandlimited_fractional_phase_contract() {
        let s = LowbandSinc16::new();
        let mut error = 0f64;
        for fi in -32..=32 {
            let f = fi as f64 / 128.;
            let x: Vec<_> = (0..128)
                .map(|i| C::from_polar(1., 2. * std::f64::consts::PI * f * i as f64))
                .collect();
            for p in 0..101 {
                let at = 50. + p as f64 / 100.;
                let expected = C::from_polar(1., 2. * std::f64::consts::PI * f * at);
                error = error.max((s.at(&x, at) - expected).norm());
            }
        }
        assert!(error < 1e-4, "16-tap complex passband error {error}");
        let x: Vec<_> = (0..128)
            .map(|i| C::from_polar(1., 0.3 * i as f64))
            .collect();
        assert!((s.at(&x, 51. + 1e-8) - s.at(&x, 51. - 1e-8)).norm() < 1e-7);
    }
    #[test]
    fn short_arrays_and_shifted_slices_are_bounded() {
        let s = LowbandSinc16::new();
        let x: Vec<_> = (0..80).map(|i| C::new(i as f64, -i as f64)).collect();
        for n in 0..65 {
            for shift in 0..4 {
                for at in [-3., 0., 0.5, n as f64 - 0.5, n as f64 + 3.] {
                    let v = s.at(&x[shift..shift + n], at);
                    assert!(v.re.is_finite() && v.im.is_finite());
                }
            }
        }
    }
}
