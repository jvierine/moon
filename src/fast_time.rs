//! Reference a finite fast-time DFT to a continuous echo delay.
pub fn window_start(delay_samples: f64, n: usize) -> i64 {
    delay_samples.round() as i64 - (n / 2) as i64
}
pub fn baseband_hz(k: usize, n: usize, fs: f64) -> f64 {
    let signed = if k < n.div_ceil(2) {
        k as isize
    } else {
        k as isize - n as isize
    };
    signed as f64 * fs / n as f64
}
#[inline]
pub fn reference_phase(f_hz: f64, start_minus_delay_s: f64) -> f64 {
    -std::f64::consts::TAU * f_hz * start_minus_delay_s
}
