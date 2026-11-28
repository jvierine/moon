use anyhow::Result;
use lunar_sar::*;
fn quantile(mut a: Vec<f64>, q: f64) -> f64 {
    a.retain(|v| v.is_finite());
    a.sort_by(f64::total_cmp);
    a[(q * (a.len() - 1) as f64) as usize]
}
fn main() -> Result<()> {
    for name in std::env::args().skip(1) {
        let f = hdf5::File::open(&name)?;
        let r = read_vec(&f, "range_from_predicted_leading_edge_km")?;
        let d = read_vec(&f, "doppler_hz")?;
        let p = read_vec(&f, "power")?;
        let mut off = vec![];
        let mut ghost = vec![];
        let mut on = vec![];
        for (i, &rr) in r.iter().enumerate() {
            for (j, &dd) in d.iter().enumerate() {
                let v = p[i * d.len() + j];
                if rr > 1900. && rr < 2200. {
                    off.push(v)
                }
                if rr > 20. && rr < 180. {
                    let width = 5.06 * (2. * rr / 1733. - (rr / 1733.).powi(2)).sqrt();
                    if dd.abs() > width + 0.5 && dd.abs() < 5.5 {
                        ghost.push(v)
                    }
                    if dd.abs() < width - 0.5 {
                        on.push(v)
                    }
                }
            }
        }
        let noise = quantile(off, 0.5);
        println!(
            "{name}: off-disc wedge median {:.2} dB, 95th {:.2} dB; on-disc median {:.2} dB",
            10. * (quantile(ghost.clone(), 0.5) / noise).log10(),
            10. * (quantile(ghost, 0.95) / noise).log10(),
            10. * (quantile(on, 0.5) / noise).log10()
        );
    }
    Ok(())
}
