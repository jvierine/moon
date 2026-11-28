//! Complete receive-epoch / recorded fast-time deramp reference for decoded complex data.
use crate::cheby::eval;
/// Returns range delay relative to the header-epoch centre, and phase correction delay.
/// The second result already includes fd_removed*q / carrier and is relative to the
/// chosen point's header-epoch midpoint. Range and phase must not be interchanged.
pub fn receive(
    point: &[f64],
    centre: &[f64],
    q: f64,
    half_s: f64,
    centre_header: f64,
    fd_removed: f64,
    carrier: f64,
    ipp: f64,
) -> (f64, f64) {
    let mid = eval(point, 0.);
    let header = eval(point, q);
    let mut fast = (centre_header + header).rem_euclid(ipp);
    let mut relative = header;
    for _ in 0..3 {
        let cr = eval(centre, q * half_s / 1800. + fast / 1800.);
        let pr = eval(point, q + fast / half_s);
        relative = pr + (cr - centre_header);
        fast = (centre_header + relative).rem_euclid(ipp);
    }
    (relative, relative - mid + fd_removed / carrier * fast)
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::cheby::*;
    use num_complex::Complex64 as C;
    #[test]
    fn cancels_independent_analytic_received_carrier_and_recorded_deramp() {
        let half = 1800.;
        let carrier = 440e6;
        let ipp = 0.062;
        let tc = |t: f64| 2.496 - 5e-7 * t + 0.5 * 3e-10 * t * t;
        let delta = |t: f64| -0.0001 + 5e-9 * t + 0.5 * 2e-12 * t * t;
        let tp = |t: f64| tc(t) + delta(t);
        let nd = nodes(13);
        let cc = fit(&nd.iter().map(|q| tc(half * q)).collect::<Vec<_>>());
        let pc = fit(&nd.iter().map(|q| delta(half * q)).collect::<Vec<_>>());
        for t in [-1800., -950., 0., 733., 1800.] {
            let fd = -carrier * (-5e-7 + 3e-10 * t);
            let mut fast = tp(t).rem_euclid(ipp);
            for _ in 0..8 {
                fast = tp(t + fast).rem_euclid(ipp);
            }
            let actual = tp(t + fast);
            let (r, p) = receive(&pc, &cc, t / half, half, tc(t), fd, carrier, ipp);
            assert!((r - (actual - tc(t))).abs() < 3e-15);
            let raw_phase = -carrier * (actual - tp(0.)) - fd * fast;
            let bulk = carrier * (tc(t) - tc(0.));
            let out = C::from_polar(
                1.,
                2. * std::f64::consts::PI * (raw_phase + bulk + carrier * p),
            );
            assert!((out - C::new(1., 0.)).norm() < 1e-5, "{t} {out}");
        }
    }
}

/// Value, first/second physical-time derivatives at one header epoch.
#[derive(Clone)]
pub struct TimeBasis {
    value: [f64; 13],
    rate: [f64; 13],
    acceleration: [f64; 13],
    n: usize,
}
impl TimeBasis {
    pub fn new(q: f64, half: f64, n: usize) -> Self {
        assert!(n <= 13);
        let mut v = [0.; 13];
        let mut d = [0.; 13];
        let mut a = [0.; 13];
        v[0] = 1.;
        v[1] = q;
        d[1] = 1.;
        for j in 2..n {
            v[j] = 2. * q * v[j - 1] - v[j - 2];
            d[j] = 2. * v[j - 1] + 2. * q * d[j - 1] - d[j - 2];
            a[j] = 4. * d[j - 1] + 2. * q * a[j - 1] - a[j - 2];
        }
        for j in 0..n {
            d[j] /= half;
            a[j] /= half * half;
        }
        Self {
            value: v,
            rate: d,
            acceleration: a,
            n,
        }
    }
    pub fn state(&self, c: &[f64]) -> [f64; 3] {
        assert_eq!(c.len(), self.n);
        let mut z = [0.; 3];
        for j in 0..self.n {
            z[0] += c[j] * self.value[j];
            z[1] += c[j] * self.rate[j];
            z[2] += c[j] * self.acceleration[j];
        }
        z
    }
}
pub fn receive_state(point: [f64; 3], centre: [f64; 3], mid: f64, fd: f64) -> (f64, f64) {
    let rate = point[1] + centre[1];
    let acceleration = point[2] + centre[2];
    let mut fast = (point[0] + centre[0]).rem_euclid(0.062);
    for _ in 0..3 {
        fast = (point[0] + centre[0] + rate * fast + 0.5 * acceleration * fast * fast)
            .rem_euclid(0.062);
    }
    (
        point[0] + rate * fast + 0.5 * acceleration * fast * fast,
        point[0] - mid + (rate + fd / 440e6) * fast + 0.5 * acceleration * fast * fast,
    )
}
#[cfg(test)]
mod state_tests {
    use super::*;
    use crate::cheby::*;
    #[test]
    fn fast_receive_state_matches_full_polynomial_reference() {
        let nd = nodes(13);
        let cc = fit(&nd
            .iter()
            .map(|q| 2.496 + 0.0003 * q + 0.00001 * q * q + 1e-7 * q.powi(3))
            .collect::<Vec<_>>());
        let pc = fit(&nd
            .iter()
            .map(|q| -0.001 + 1e-6 * q + 1e-7 * q * q + 2e-8 * q.powi(4))
            .collect::<Vec<_>>());
        for q in [-1., -0.73, 0., 0.33, 1.] {
            let basis = TimeBasis::new(q, 1800., 13);
            let c = basis.state(&cc);
            let p = basis.state(&pc);
            let fd = -440e6 * c[1];
            let a = receive(&pc, &cc, q, 1800., c[0], fd, 440e6, 0.062);
            let b = receive_state(p, c, eval(&pc, 0.), fd);
            assert!((a.0 - b.0).abs() < 1e-14);
            assert!((a.1 - b.1).abs() * 440e6 * 2. * std::f64::consts::PI < 3e-5);
        }
    }
}
/// Same receive-time model with centre folding hoisted out of the per-pixel loop.
/// Lunar relative delays must span less than one IPP, as checked by this experiment.
#[inline]
pub fn receive_folded(p: [f64; 3], c: [f64; 3], fold: f64, mid: f64, fd: f64) -> (f64, f64) {
    let wrap = |q: f64| {
        if q < 0. {
            q + 0.062
        } else if q >= 0.062 {
            q - 0.062
        } else {
            q
        }
    };
    let rate = p[1] + c[1];
    let acc = p[2] + c[2];
    let base = fold + p[0];
    let mut fast = wrap(base);
    for _ in 0..3 {
        fast = wrap(base + rate * fast + 0.5 * acc * fast * fast);
    }
    (
        p[0] + rate * fast + 0.5 * acc * fast * fast,
        p[0] - mid + (rate + fd / 440e6) * fast + 0.5 * acc * fast * fast,
    )
}
