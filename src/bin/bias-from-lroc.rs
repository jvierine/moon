//! Convert per-look LROC registration shifts into delay and Doppler biases.
//!
//! bias-from-lroc PATCH_H5=SHIFTS_H5...
//! For each look, a range shift s_r (km) is a delay error s_r * range_delay_s_per_km and a
//! cross-range shift s_c is a Doppler error -doppler_rate * s_c / (2 pi). Prints per-site
//! series and the across-site mean and spread of both, per look and overall.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    ensure!(!a.is_empty(), "usage: bias-from-lroc PATCH_H5=SHIFTS_H5...");
    let mut all_tau: Vec<Vec<f64>> = Vec::new();
    let mut all_df: Vec<Vec<f64>> = Vec::new();
    for spec in &a {
        let (patch, shifts) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected PATCH=SHIFTS"))?;
        let p = hdf5::File::open(patch)?;
        let s = hdf5::File::open(shifts)?;
        let delay = read_vec(&p, "range_delay_s_per_km")?;
        let rate = read_vec(&p, "doppler_rate_rad_per_km_s")?;
        let sr = read_vec(&s, "shift_range_km")?;
        let sc = read_vec(&s, "shift_cross_km")?;
        let tau: Vec<f64> = sr.iter().zip(&delay).map(|(r, d)| r * d).collect();
        let df: Vec<f64> = sc.iter().zip(&rate).map(|(c, k)| -k * c / std::f64::consts::TAU).collect();
        let name = std::path::Path::new(patch).file_stem().unwrap().to_string_lossy().to_string();
        println!(
            "{name:>18}  delay bias (us): {}",
            tau.iter().map(|v| format!("{:6.2}", v * 1e6)).collect::<Vec<_>>().join(" ")
        );
        println!(
            "{:>18}  Doppler (mHz):   {}",
            "",
            df.iter().map(|v| format!("{:6.2}", v * 1e3)).collect::<Vec<_>>().join(" ")
        );
        all_tau.push(tau);
        all_df.push(df);
    }
    let stats = |v: &[Vec<f64>]| {
        let x: Vec<f64> = v.iter().flatten().copied().collect();
        let m = x.iter().sum::<f64>() / x.len() as f64;
        let sd = (x.iter().map(|y| (y - m).powi(2)).sum::<f64>() / x.len() as f64).sqrt();
        let site_means: Vec<f64> = v.iter().map(|s| s.iter().sum::<f64>() / s.len() as f64).collect();
        (m, sd, site_means)
    };
    let (mt, st, sm_t) = stats(&all_tau);
    let (mf, sf, sm_f) = stats(&all_df);
    println!("delay bias: mean {:.3} us, spread {:.3} us; site means {:?}", mt * 1e6, st * 1e6, sm_t.iter().map(|v| (v * 1e8).round() / 100.).collect::<Vec<_>>());
    println!("Doppler bias: mean {:.3} mHz, spread {:.3} mHz; site means {:?}", mf * 1e3, sf * 1e3, sm_f.iter().map(|v| (v * 1e5).round() / 100.).collect::<Vec<_>>());
    Ok(())
}
