use anyhow::{ensure, Result};
use lunar_sar::*;
use std::path::Path;
fn median(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let h = hdf5::File::open(Path::new(&a[1]).join("focused-hour/focused-maps.h5"))?;
    let p = read_vec(&h, "focused_power")?;
    let c = read_vec(&h, "subaperture_coherence")?;
    let psf = read_vec(&h, "synthetic_psf_power")?;
    let n = 81 * 161;
    let mut times = vec![];
    for rank in 0..128 {
        let file =
            hdf5::File::open(Path::new(&a[1]).join(format!("focused-hour/echoes-{rank:03}.h5")))?;
        times.extend(read_vec(&file, "utc_s")?);
    }
    times.sort_by(f64::total_cmp);
    let mut gaps = 0usize;
    for pair in times.windows(2) {
        let dt = pair[1] - pair[0];
        ensure!(dt > 0.03, "duplicated or reversed pulse time");
        let steps = (dt / 0.062).round();
        ensure!(
            (dt - steps * 0.062).abs() < 5e-5,
            "pulse cadence inconsistent"
        );
        if steps > 1. {
            gaps += steps as usize - 1;
        }
    }
    println!(
        "{} unique pulses, {} missing IPPs; {} to {}",
        times.len(),
        gaps,
        stamp(times[0]),
        stamp(*times.last().unwrap())
    );
    for branch in 0..2 {
        let start = branch * n;
        let peak = (start..start + n)
            .max_by(|i, j| p[*i].total_cmp(&p[*j]))
            .unwrap();
        let opposite = (0..n)
            .map(|i| psf[((1 - branch) * n + i) * 2 + branch])
            .fold(0f64, f64::max);
        println!("{}: peak power {:.6e}, coherence at peak {:.4}, median coherence {:.4}, opposite-branch point-target peak {:.2} dB",if branch==0{"north"}else{"south"},p[peak],c[peak],median(c[start..start+n].to_vec()),10.*opposite.log10());
    }
    Ok(())
}
