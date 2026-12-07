//! Stabilized inverse LFM filter; no detected power or slow-time phase averaging.
use crate::{reference, Header};
use anyhow::{ensure, Result};
use num_complex::Complex64 as C;
use rustfft::{Fft, FftPlanner};
use std::sync::Arc;
pub struct Deconvolver {
    n: usize,
    nref: usize,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
    pub kernel: Vec<C>,
    pub response: Vec<C>,
    pub regularization: f64,
}
impl Deconvolver {
    pub fn new(h: &Header) -> Result<Self> {
        ensure!(
            (h.fs == 400e3 && h.bandwidth()? == 300e3) || (h.fs == 4e6 && h.bandwidth()? == 4e6) || (h.fs == 16e6 && h.bandwidth()? == 16e6),
            "unsupported native LFM layout"
        );
        let refcode = reference(h)?;
        let nref = refcode.len();
        let n = (h.ns + nref - 1).next_power_of_two();
        let mut plan = FftPlanner::new();
        let forward = plan.plan_fft_forward(n);
        let inverse = plan.plan_fft_inverse(n);
        let mut r = vec![C::default(); n];
        r[..nref].copy_from_slice(&refcode);
        forward.process(&mut r);
        let mut powers: Vec<_> = r.iter().map(|v| v.norm_sqr()).collect();
        powers.sort_by(f64::total_cmp);
        let regularization = 1e-3 * powers[powers.len() / 2];
        let mut response = vec![C::default(); n];
        let mut kernel = vec![C::default(); n];
        let cutoff = h.bandwidth()? / 2.;
        let mut peak = 0.;
        for i in 0..n {
            let f = i.min(n - i) as f64 * h.fs / n as f64;
            let w = if f < 0.9 * cutoff {
                1.
            } else if f < cutoff {
                0.5 + 0.5 * (std::f64::consts::PI * (f - 0.9 * cutoff) / (0.1 * cutoff)).cos()
            } else {
                0.
            };
            kernel[i] = r[i].conj() * w / (r[i].norm_sqr() + regularization);
            response[i] = r[i] * kernel[i];
            peak += response[i].re / n as f64;
        }
        ensure!(peak > 0., "inverse-filter gain");
        for v in &mut kernel {
            *v /= n as f64 * peak;
        }
        for v in &mut response {
            *v /= n as f64 * peak;
        }
        inverse.process(&mut response);
        Ok(Self {
            n,
            nref,
            forward,
            inverse,
            kernel,
            response,
            regularization,
        })
    }
    pub fn apply(&self, x: &[C]) -> Result<Vec<C>> {
        ensure!(x.len() + self.nref - 1 <= self.n, "layout changed");
        let mut a = vec![C::default(); self.n];
        a[..x.len()].copy_from_slice(x);
        self.forward.process(&mut a);
        for (i, v) in a.iter_mut().enumerate() {
            *v *= self.kernel[i]
        }
        self.inverse.process(&mut a);
        Ok(a[..x.len() - self.nref + 1].to_vec())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn inverse_preserves_delay_and_complex_amplitude() {
        for (fs, bw, ipp) in [(400e3, 3, 63000.), (4e6, 1, 62000.)] {
            let h = Header {
                utc: 0.,
                ns: 18000,
                fs,
                wave: 0,
                bw,
                freq: 440e6,
                front_us: 0.,
                ipp_us: ipp,
                pulse_us: 2000.,
                az: 0.,
                el: 0.,
                code_us: 1999.,
            };
            let r = reference(&h).unwrap();
            let mut x = vec![C::default(); h.ns];
            let amplitude = C::new(0.4, -0.7);
            for (i, v) in r.iter().enumerate() {
                x[1500 + i] = v * amplitude;
            }
            let d = Deconvolver::new(&h).unwrap();
            let y = d.apply(&x).unwrap();
            let peak = (0..y.len())
                .max_by(|i, j| y[*i].norm_sqr().total_cmp(&y[*j].norm_sqr()))
                .unwrap();
            assert_eq!(peak, 1500);
            assert!((y[1500] - amplitude).norm() < 1e-9);
        }
    }
}
