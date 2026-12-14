use anyhow::{ensure, Result};
use lunar_sar::read_vec;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 5,
        "fast-phase-audit REFERENCE OTHER START_S END_S"
    );
    let load = |p: &str| -> Result<_> {
        let f = hdf5::File::open(p)?;
        Ok((read_vec(&f, "utc_s")?, read_vec(&f, "phase_rad")?))
    };
    let (t, x) = load(&a[1])?;
    let (s, y) = load(&a[2])?;
    let start = a[3].parse::<f64>()?;
    let end = a[4].parse::<f64>()?;
    let mut v = vec![];
    for (&u, &p) in t.iter().zip(&x) {
        if u < t[0] + start || u > t[0] + end {
            continue;
        }
        let j = s.partition_point(|&r| r < u);
        if j > 0 && j < s.len() {
            v.push((
                u - t[0] - (start + end) * 0.5,
                p - y[j - 1] - (y[j] - y[j - 1]) * (u - s[j - 1]) / (s[j] - s[j - 1]),
            ));
        }
    }
    ensure!(v.len() > 100);
    let n = v.len() as f64;
    let mx = v.iter().map(|r| r.0).sum::<f64>() / n;
    let my = v.iter().map(|r| r.1).sum::<f64>() / n;
    let slope = v.iter().map(|r| (r.0 - mx) * (r.1 - my)).sum::<f64>()
        / v.iter().map(|r| (r.0 - mx).powi(2)).sum::<f64>();
    let rms = (v
        .iter()
        .map(|r| (r.1 - my - slope * (r.0 - mx)).powi(2))
        .sum::<f64>()
        / n)
        .sqrt();
    println!(
        "slope {:.5} Hz rms {:.3} rad",
        slope / std::f64::consts::TAU,
        rms
    );
    Ok(())
}
