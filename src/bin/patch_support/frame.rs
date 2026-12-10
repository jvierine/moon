//! Locally linear barycentric states for sub-0.1-second light-time iterations.
use lunar_sar::spice::{add, mul, norm, sub, Spice, V};
use anyhow::Result;
static IPP: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
/// Sets the inter-pulse period used by Frame::delay for the rest of the process (first call wins).
pub fn set_ipp(ipp: f64) {
    let _ = IPP.set(ipp);
}
#[derive(Clone)]
pub struct Frame {
    pub data: [f64; 36],
}
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
impl Frame {
    pub fn prepare(s: &Spice, t: f64) -> Result<Self> {
        let mut data = [0.; 36];
        // Receiver (a separate site for bistatic links) and transmitter at t - 2.4 s below.
        let rx = s.rx_site(t)?;
        let vr = mul(sub(s.rx_site(t + 0.5)?, s.rx_site(t - 0.5)?), 1.);
        let m = s.position("MOON", t - 1.2)?;
        let vm = sub(s.position("MOON", t - 0.7)?, s.position("MOON", t - 1.7)?);
        for (i, v) in [rx, vr, m, vm].iter().enumerate() {
            data[i * 3..i * 3 + 3].copy_from_slice(v);
        }
        for j in 0..3 {
            let mut e = [0.; 3];
            e[j] = 1.;
            let r = s.rotate("MOON_ME", "J2000", t - 1.2, e)?;
            let dr = sub(
                s.rotate("MOON_ME", "J2000", t - 0.7, e)?,
                s.rotate("MOON_ME", "J2000", t - 1.7, e)?,
            );
            for i in 0..3 {
                data[12 + i * 3 + j] = r[i];
                data[21 + i * 3 + j] = dr[i];
            }
        }
        let tx = s.site(t - 2.4)?;
        let vt = sub(s.site(t - 1.9)?, s.site(t - 2.9)?);
        data[30..33].copy_from_slice(&tx);
        data[33..36].copy_from_slice(&vt);
        Ok(Self { data })
    }
    fn v(&self, k: usize) -> V {
        self.data[k..k + 3].try_into().unwrap()
    }
    fn rotate(&self, x: V, delta: f64) -> V {
        let mut y = [0.; 3];
        for i in 0..3 {
            for j in 0..3 {
                y[i] += (self.data[12 + i * 3 + j] + self.data[21 + i * 3 + j] * delta) * x[j];
            }
        }
        y
    }
    /// Two-way delay with the experiment's inter-pulse period (set_ipp; 0.062 s by default).
    pub fn delay(&self, x: V) -> f64 {
        self.delay_with_ipp(x, *IPP.get().unwrap_or(&0.062))
    }
    /// Two-way delay with the header time taken as the start of a receive interval of `ipp` s.
    pub fn delay_with_ipp(&self, x: V, ipp: f64) -> f64 {
        let mut q = 0.02;
        let mut tau = 2.38;
        for _ in 0..4 {
            let rx = add(self.v(0), mul(self.v(3), q));
            let mut down = tau / 2.;
            let mut target = [0.; 3];
            for _ in 0..5 {
                let delta = q + 1.2 - down;
                target = add(add(self.v(6), mul(self.v(9), delta)), self.rotate(x, delta));
                down = norm(sub(rx, target)) / lunar_sar::LIGHT;
            }
            let mut up = down;
            for _ in 0..5 {
                let delta = q + 2.4 - down - up;
                let tx = add(self.v(30), mul(self.v(33), delta));
                up = norm(sub(tx, target)) / lunar_sar::LIGHT;
            }
            tau = down + up;
            q = tau.rem_euclid(ipp);
        }
        tau
    }
    pub fn view(&self) -> V {
        let v = sub(self.v(0), self.v(6));
        let mut body = [0.; 3];
        for j in 0..3 {
            for i in 0..3 {
                body[j] += self.data[12 + i * 3 + j] * v[i];
            }
        }
        body
    }
    pub fn incidence_cos(&self, x: V) -> f64 {
        let v = self.view();
        let r = sub(v, x);
        dot(x, r) / (norm(x) * norm(r))
    }
}
