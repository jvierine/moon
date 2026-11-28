//! Paired optimized-kernel benchmark; observations are private HDF5, not a performance claim.
use anyhow::Result;
use lunar_sar::{
    resample::{LowbandSinc16, Sinc},
    *,
};
use num_complex::Complex64 as C;
use std::hint::black_box;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let root = std::path::Path::new(&a[1]);
    let h = hdf5::File::open(root.join("full-hour/echoes-000.h5"))?;
    let grid = read_vec(&h, "coarse_relative_range_grid_km")?;
    let nr = grid[2] as usize;
    let raw = h.dataset("coarse_re_im")?.read_raw::<f32>()?;
    let data: Vec<_> = raw
        .chunks_exact(2)
        .map(|v| C::new(v[0] as f64, v[1] as f64))
        .collect();
    let rows = data.len() / nr;
    let old = Sinc::new();
    let new = LowbandSinc16::new();
    let mut timed = vec![];
    let mut check = 0.;
    let mut energy = 0.;
    let mut count = 0.;
    for i in 0..20000 {
        let row = &data[i % rows * nr..(i % rows + 1) * nr];
        let p = 3000. + (i % 211) as f64 / 271.;
        let x = old.at(row, p);
        let y = new.at(row, p);
        if x.re.is_finite() && x.im.is_finite() {
            check += (x - y).norm_sqr();
            energy += x.norm_sqr();
            count += 1.;
        }
    }
    for trial in 0..9 {
        for method in if trial % 2 == 0 { [0, 1] } else { [1, 0] } {
            let begin = std::time::Instant::now();
            let mut sum = C::default();
            for i in 0..200000 {
                let row = black_box(&data[i % rows * nr..(i % rows + 1) * nr]);
                let p = black_box(3000. + (i % 211) as f64 / 271.);
                let value = if method == 0 {
                    old.at(row, p)
                } else {
                    new.at(row, p)
                };
                sum += value;
            }
            black_box(sum);
            timed.extend([trial as f64, method as f64, begin.elapsed().as_secs_f64()]);
        }
    }
    let out = hdf5::File::create(&a[2])?;
    save_vec(&out, "paired_wall_seconds", &timed)?;
    save_vec(&out, "working_shape_rows_range", &[rows as f64, nr as f64])?;
    save_vec(
        &out,
        "recorded_voltage_check",
        &[(check / energy).sqrt(), count],
    )?;
    text(&out, "processing", include_str!("bench-resample.rs"))?;
    println!(
        "Recorded-data normalized RMS interpolation difference {:.6e}, {} samples",
        (check / energy).sqrt(),
        count
    );
    for method in 0..2 {
        let mut v: Vec<_> = timed
            .chunks_exact(3)
            .filter(|x| x[1] as usize == method && x[0] > 0.)
            .map(|x| x[2])
            .collect();
        v.sort_by(f64::total_cmp);
        println!(
            "method {method}: min/median/max {:.6}/{:.6}/{:.6} seconds",
            v[0],
            v[v.len() / 2],
            v[v.len() - 1]
        );
    }
    Ok(())
}
