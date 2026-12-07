//! Interference mask: pulses whose echo-free receive-window tail is much stronger than the noise.
//!
//! pulse-mask ROOT OUT_H5 [--threshold K] [--tail F] [--threads N]
//!
//! For every decoded pulse of ROOT (the experiment's echo shards), the mean power of the last
//! fraction F (default 0.1) of the receive window is computed. That part lies beyond the far limb
//! of the Moon, so it holds only noise and interference. Pulses whose tail power exceeds K
//! (default 3) times the noise level are masked; the noise level is the median tail power over
//! all pulses (a detection statistic, not a data product). OUT_H5 holds utc_s, tail_power and
//! masked (1 = masked) for every pulse in time order, masked_utc_s for fft-patch-looks and
//! autofocus-sharpness --pulse-mask, and the threshold settings.
use anyhow::{ensure, Result};
use lunar_sar::*;
use std::path::Path;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: pulse-mask ROOT OUT_H5 [--threshold K] [--tail F] [--threads N]");
    let opt = |k: &str| a.iter().position(|s| s == k).map(|i| a[i + 1].clone());
    let k: f64 = opt("--threshold").map(|s| s.parse()).transpose()?.unwrap_or(3.);
    let tail: f64 = opt("--tail").map(|s| s.parse()).transpose()?.unwrap_or(0.1);
    let threads: usize = opt("--threads").map(|s| s.parse()).transpose()?.unwrap_or(16);
    ensure!(tail > 0. && tail < 0.5, "--tail must be in (0, 0.5)");
    let root = Path::new(&a[1]);
    let exp = Experiment::open(root)?;
    let shards: Vec<usize> = (0..exp.echo_shards).collect();
    let per: Vec<Vec<(f64, f64)>> = std::thread::scope(|s| {
        let hs: Vec<_> = shards
            .chunks(exp.echo_shards.div_ceil(threads))
            .map(|chunk| {
                let (root, exp) = (root, &exp);
                s.spawn(move || -> Result<Vec<(f64, f64)>> {
                    let mut out = vec![];
                    for &sh in chunk {
                        let h = hdf5::File::open(root.join(&exp.echo_dir).join(format!("rank-{sh:03}.h5")))?;
                        let t = read_vec(&h, "utc_s")?;
                        let ds = h.dataset("complex_echo")?;
                        let (rows, ns) = (ds.shape()[0], ds.shape()[1]);
                        let a0 = ((1. - tail) * ns as f64) as usize;
                        for r0 in (0..rows).step_by(64) {
                            let r1 = (r0 + 64).min(rows);
                            let v = ds.read_slice::<f32, _, ndarray::Ix3>((r0..r1, a0..ns, ..))?;
                            for (i, row) in v.outer_iter().enumerate() {
                                let p = row.iter().map(|x| (*x as f64) * (*x as f64)).sum::<f64>() / (ns - a0) as f64;
                                out.push((t[r0 + i], p));
                            }
                        }
                    }
                    Ok(out)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect::<Result<Vec<_>>>()
    })?;
    let mut all: Vec<(f64, f64)> = per.into_iter().flatten().collect();
    all.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut p: Vec<f64> = all.iter().map(|x| x.1).collect();
    p.sort_by(f64::total_cmp);
    let noise = p[p.len() / 2];
    let masked: Vec<f64> = all.iter().map(|x| if x.1 > k * noise { 1. } else { 0. }).collect();
    let bad: Vec<f64> = all.iter().zip(&masked).filter(|(_, m)| **m > 0.).map(|(x, _)| x.0).collect();
    println!("{} pulses, {} masked ({:.2} %), threshold {k} x noise {noise:.4e}", all.len(), bad.len(), 100. * bad.len() as f64 / all.len() as f64);
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "utc_s", &all.iter().map(|x| x.0).collect::<Vec<_>>())?;
    save_vec(&o, "tail_power", &all.iter().map(|x| x.1).collect::<Vec<_>>())?;
    save_vec(&o, "masked", &masked)?;
    save_vec(&o, "masked_utc_s", &bad)?;
    save_vec(&o, "noise_tail_power", &[noise])?;
    save_vec(&o, "threshold_factor", &[k])?;
    save_vec(&o, "tail_fraction", &[tail])?;
    text(&o, "processing", &format!("Per pulse, mean power of the last {tail} of the decoded receive window (beyond the far limb). Masked where it exceeds {k} times the median over all pulses."))?;
    Ok(())
}
