use anyhow::{ensure, Result};
use lunar_sar::read_vec;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let old = hdf5::File::open(&a[1])?;
    let new = hdf5::File::open(&a[2])?;
    let mut x = read_vec(&old, "power_pooled_500m")?;
    let y = read_vec(&new, "pooled_look_power")?;
    if x.len() == 4 * y.len() {
        let n = (x.len() as f64).sqrt() as usize;
        ensure!(n * n == x.len() && n % 2 == 0);
        x = (0..n / 2)
            .flat_map(|j| {
                (0..n / 2).map({
                    let x = &x;
                    move |i| {
                        (x[(2 * j) * n + 2 * i]
                            + x[(2 * j) * n + 2 * i + 1]
                            + x[(2 * j + 1) * n + 2 * i]
                            + x[(2 * j + 1) * n + 2 * i + 1])
                            / 4.
                    }
                })
            })
            .collect();
    }
    ensure!(x.len() == y.len());
    let error = x.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum::<f64>();
    let scale = x.iter().map(|v| v * v).sum::<f64>();
    let rms = (error / scale).sqrt();
    println!("Raw-power RMS relative difference after shared-core refactor: {rms:.6e}");
    let c0 = read_vec(&old, "delay_cheby_coefficients_s")?;
    let c1 = read_vec(&new, "delay_cheby_coefficients_s")?;
    ensure!(c0.len() == c1.len());
    let bound = c0
        .chunks_exact(13)
        .zip(c1.chunks_exact(13))
        .map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum::<f64>())
        .fold(0f64, f64::max)
        * std::f64::consts::TAU
        * 440e6;
    println!("Maximum per-polynomial phase-difference bound: {bound:.6e} rad");
    ensure!(bound < 1e-3, "geometry regression");
    // Constants becoming runtime settings change floating-point rounding.
    // The phase bound stays below 0.001 rad (well below the independent
    // geometry holdout error), with a separate 10 ppm raw-power bound.
    ensure!(rms < 1e-5, "raw focus regression");
    Ok(())
}
