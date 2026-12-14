//! Type-1 non-uniform FFT on a 2-D grid: f(x_j, y_l) = sum_s c_s exp(i (kx_s x_j + ky_s y_l)),
//! with x_j = j dx and y_l = l dy for j in [-nx/2, nx/2), l in [-ny/2, ny/2).
//! Kaiser-Bessel gridding onto a twice-oversampled grid, inverse FFT, then deapodization.
//! Wavenumbers must satisfy |kx| <= pi/dx and |ky| <= pi/dy.
use num_complex::{Complex32, Complex64};
use rustfft::FftPlanner;

const SIGMA: usize = 2;
const HALF: f64 = 3.0; // kernel half-width in oversampled grid cells
const BETA: f64 = 13.855; // pi * sqrt((2*HALF/SIGMA)^2 (SIGMA-1/2)^2 - 0.8) for SIGMA = 2

fn bessel_i0(x: f64) -> f64 {
    let (mut sum, mut term, q) = (1.0, 1.0, 0.25 * x * x);
    for k in 1..60 {
        term *= q / (k * k) as f64;
        sum += term;
        if term < 1e-17 * sum {
            break;
        }
    }
    sum
}

fn kernel(u: f64) -> f64 {
    let r = u / HALF;
    if r.abs() >= 1. {
        0.
    } else {
        bessel_i0(BETA * (1. - r * r).sqrt())
    }
}

/// Fourier transform of the kernel at output index j of an m-point oversampled grid.
fn deapodization(j: f64, m: usize) -> f64 {
    let n = 2000;
    let h = 2. * HALF / n as f64;
    (0..=n)
        .map(|i| {
            let u = -HALF + i as f64 * h;
            let w = if i == 0 || i == n { 0.5 } else { 1. };
            w * kernel(u) * (std::f64::consts::TAU * u * j / m as f64).cos()
        })
        .sum::<f64>()
        * h
}

pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    mx: usize,
    my: usize,
    pub data: Vec<Complex32>,
}

impl Grid {
    pub fn allocation_bytes(nx: usize, ny: usize) -> u128 {
        nx as u128 * ny as u128 * (SIGMA * SIGMA * std::mem::size_of::<Complex32>()) as u128
    }
    pub fn new(nx: usize, ny: usize, dx: f64, dy: f64) -> Self {
        let (mx, my) = (SIGMA * nx, SIGMA * ny);
        Self { nx, ny, dx, dy, mx, my, data: vec![Complex32::default(); mx * my] }
    }
    /// Spread one sample onto the oversampled grid.
    pub fn add(&mut self, kx: f64, ky: f64, c: Complex64) {
        let ux = kx * self.dx * self.mx as f64 / std::f64::consts::TAU;
        let uy = ky * self.dy * self.my as f64 / std::f64::consts::TAU;
        let (x0, y0) = ((ux - HALF).ceil() as i64, (uy - HALF).ceil() as i64);
        let mut wx = [0.; 7];
        for (i, w) in wx.iter_mut().enumerate() {
            *w = kernel((x0 + i as i64) as f64 - ux);
        }
        for iy in 0..7 {
            let wy = kernel((y0 + iy) as f64 - uy);
            if wy == 0. {
                continue;
            }
            let row = (y0 + iy).rem_euclid(self.my as i64) as usize * self.mx;
            for (ix, &w) in wx.iter().enumerate() {
                if w != 0. {
                    let v = c * (w * wy);
                    let k = row + (x0 + ix as i64).rem_euclid(self.mx as i64) as usize;
                    self.data[k] += Complex32::new(v.re as f32, v.im as f32);
                }
            }
        }
    }
    /// Raw buffer access for summing partial grids across ranks.
    pub fn as_f32_mut(&mut self) -> &mut [f32] {
        unsafe { std::slice::from_raw_parts_mut(self.data.as_mut_ptr() as *mut f32, self.data.len() * 2) }
    }
    pub fn as_f32(&self) -> &[f32] {
        unsafe { std::slice::from_raw_parts(self.data.as_ptr() as *const f32, self.data.len() * 2) }
    }
    /// Image f[l][j] for j in [-nx/2, nx/2), l in [-ny/2, ny/2), row-major in (l, j).
    pub fn image(&self) -> Vec<Complex64> {
        let mut g: Vec<Complex64> = self.data.iter().map(|z| Complex64::new(z.re as f64, z.im as f64)).collect();
        let mut planner = FftPlanner::<f64>::new();
        let fx = planner.plan_fft_inverse(self.mx);
        for row in g.chunks_exact_mut(self.mx) {
            fx.process(row);
        }
        let fy = planner.plan_fft_inverse(self.my);
        let mut column = vec![Complex64::default(); self.my];
        for x in 0..self.mx {
            for y in 0..self.my {
                column[y] = g[y * self.mx + x];
            }
            fy.process(&mut column);
            for y in 0..self.my {
                g[y * self.mx + x] = column[y];
            }
        }
        let cx: Vec<f64> = (0..self.nx).map(|j| deapodization(j as f64 - (self.nx / 2) as f64, self.mx)).collect();
        let cy: Vec<f64> = (0..self.ny).map(|l| deapodization(l as f64 - (self.ny / 2) as f64, self.my)).collect();
        let mut out = vec![Complex64::default(); self.nx * self.ny];
        for l in 0..self.ny {
            let y = (l as i64 - (self.ny / 2) as i64).rem_euclid(self.my as i64) as usize;
            for j in 0..self.nx {
                let x = (j as i64 - (self.nx / 2) as i64).rem_euclid(self.mx as i64) as usize;
                out[l * self.nx + j] = g[y * self.mx + x] / (cx[j] * cy[l]);
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn matches_direct_sum() {
        let (nx, ny, dx, dy) = (64, 40, 0.05, 0.3);
        let mut grid = Grid::new(nx, ny, dx, dy);
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let samples: Vec<_> = (0..500)
            .map(|_| {
                let kx = (2. * rnd() - 1.) * std::f64::consts::PI / dx * 0.98;
                let ky = (2. * rnd() - 1.) * std::f64::consts::PI / dy * 0.98;
                (kx, ky, Complex64::new(rnd() - 0.5, rnd() - 0.5))
            })
            .collect();
        for &(kx, ky, c) in &samples {
            grid.add(kx, ky, c);
        }
        let img = grid.image();
        let mut err = 0f64;
        let mut norm = 0f64;
        for (l, j) in [(0, 0), (5, 17), (39, 63), (20, 32), (11, 2)] {
            let (x, y) = ((j as f64 - 32.) * dx, (l as f64 - 20.) * dy);
            let direct: Complex64 = samples.iter().map(|&(kx, ky, c)| c * Complex64::from_polar(1., kx * x + ky * y)).sum();
            err = err.max((img[l * nx + j] - direct).norm());
            norm = norm.max(direct.norm());
        }
        assert!(err < 2e-4 * norm.max(1.), "NUFFT error {err} relative to {norm}");
    }
}
