//! Compare two patch-look products on the same 0.5 km cell grid, look by look.
//!
//! compare-patch-looks A_H5 B_H5
//! Reports, over cells supported in both: correlation of dB power, median dB difference
//! (A minus B), and the integer-cell shift of B that best matches A within +-8 cells.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 3, "usage: compare-patch-looks A_H5 B_H5");
    let load = |p: &str| -> Result<(Vec<f64>, Vec<f64>, usize, usize)> {
        let h = hdf5::File::open(p)?;
        let ds = h.dataset("normalized_look_power")?;
        let s = ds.shape();
        Ok((ds.read_raw::<f64>()?, read_vec(&h, "east_km")?, s[0], s[1]))
    };
    let (pa, ea, la, na) = load(&a[1])?;
    let (pb, eb, lb, nb) = load(&a[2])?;
    ensure!(la == lb && na == nb && ea.iter().zip(&eb).all(|(x, y)| (x - y).abs() < 1e-9), "grids differ");
    let n = na;
    let db = |v: f64| if v.is_finite() && v > 0. { 10. * v.log10() } else { f64::NAN };
    println!("look  corr_dB  median_diff_dB  best_shift_east_cells  best_shift_north_cells  corr_at_best");
    for k in 0..la {
        let x: Vec<f64> = pa[k * n * n..(k + 1) * n * n].iter().map(|&v| db(v)).collect();
        let y: Vec<f64> = pb[k * n * n..(k + 1) * n * n].iter().map(|&v| db(v)).collect();
        let corr = |dx: i64, dy: i64| -> (f64, f64) {
            let (mut s, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0., 0., 0., 0., 0., 0.);
            let mut diffs = Vec::new();
            for j in 0..n as i64 {
                for i in 0..n as i64 {
                    let (i2, j2) = (i + dx, j + dy);
                    if !(0..n as i64).contains(&i2) || !(0..n as i64).contains(&j2) {
                        continue;
                    }
                    let (u, v) = (x[(j * n as i64 + i) as usize], y[(j2 * n as i64 + i2) as usize]);
                    if u.is_finite() && v.is_finite() {
                        s += 1.;
                        sx += u;
                        sy += v;
                        sxx += u * u;
                        syy += v * v;
                        sxy += u * v;
                        if dx == 0 && dy == 0 {
                            diffs.push(u - v);
                        }
                    }
                }
            }
            let c = (sxy / s - sx / s * sy / s) / ((sxx / s - (sx / s).powi(2)).sqrt() * (syy / s - (sy / s).powi(2)).sqrt());
            diffs.sort_by(f64::total_cmp);
            (c, if diffs.is_empty() { f64::NAN } else { diffs[diffs.len() / 2] })
        };
        let (c0, med) = corr(0, 0);
        let mut best = (0, 0, c0);
        for dy in -8..=8 {
            for dx in -8..=8 {
                let c = corr(dx, dy).0;
                if c > best.2 {
                    best = (dx, dy, c);
                }
            }
        }
        println!("{:4}  {:7.3}  {:14.2}  {:21}  {:22}  {:12.3}", k + 1, c0, med, best.0, best.1, best.2);
    }
    Ok(())
}
