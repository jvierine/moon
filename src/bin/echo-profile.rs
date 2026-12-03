//! Mean echo power against fast-time sample in a recorded echo file, in 0.1 ms blocks, to find the
//! samples that hold only receiver noise (before the leading edge or beyond the limb).
//! echo-profile RANK_H5 [ROWS]
use anyhow::Result;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("complex_echo")?;
    let (rows, ns) = (ds.shape()[0], ds.shape()[1]);
    let m: usize = a.get(2).map(|s| s.parse()).transpose()?.unwrap_or(200).min(rows);
    let v: Vec<f32> = ds.read_slice::<f32, _, ndarray::Ix3>((0..m, .., ..))?.into_iter().collect();
    let gate = lunar_sar::read_vec(&h, "gate_start_s")?[0];
    let fs = lunar_sar::read_vec(&h, "sample_rate_hz")?[0];
    let block = (1e-4 * fs) as usize;
    for b in 0..ns / block {
        let mut s = 0f64;
        for r in 0..m {
            for i in b * block..(b + 1) * block {
                let (re, im) = (v[(r * ns + i) * 2] as f64, v[(r * ns + i) * 2 + 1] as f64);
                s += re * re + im * im;
            }
        }
        println!("{:.2} ms (gate + {:.2} ms): {:.4e}", (gate + b as f64 * block as f64 / fs) * 1e3, b as f64 * block as f64 / fs * 1e3, s / (m * block) as f64);
    }
    Ok(())
}
