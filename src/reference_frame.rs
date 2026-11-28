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
