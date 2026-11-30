//! Compare image sharpness of the same patches imaged with different phase corrections.
//!
//! sharpness-report A_DIR B_DIR NAME...
//! For each patch NAME.h5 present in both directories: per-look normalised contrast
//! N sum P^2 / (sum P)^2 over cells supported in both products, and the same for the mean of
//! all looks. Prints, per look, the median over patches of contrast(B)/contrast(A) - 1, and
//! how many patches are sharper with B. Positive means B is sharper.
use anyhow::{ensure, Result};
use std::path::Path;

fn load(p: &Path) -> Result<(Vec<f64>, usize, usize)> {
    let h = hdf5::File::open(p)?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    Ok((ds.read_raw::<f64>()?, s[0], s[1]))
}

fn contrast(v: &[f64], mask: &[bool]) -> f64 {
    let (mut s1, mut s2, mut n) = (0., 0., 0.);
    for (x, &m) in v.iter().zip(mask) {
        if m {
            s1 += x;
            s2 += x * x;
            n += 1.;
        }
    }
    n * s2 / (s1 * s1)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: sharpness-report A_DIR B_DIR NAME...");
    let mut per_look: Vec<Vec<f64>> = Vec::new();
    let mut multi: Vec<f64> = Vec::new();
    for name in &a[3..] {
        let (pa, la, n) = load(&Path::new(&a[1]).join(format!("{name}.h5")))?;
        let (pb, lb, nb) = load(&Path::new(&a[2]).join(format!("{name}.h5")))?;
        ensure!(la == lb && n == nb, "{name}: products differ in shape");
        if per_look.is_empty() {
            per_look = vec![Vec::new(); la];
        }
        let cells = n * n;
        let ok = |p: &[f64], i: usize| p[i].is_finite() && p[i] > 0.;
        let mask: Vec<bool> = (0..cells).map(|i| (0..la).all(|k| ok(&pa, k * cells + i) && ok(&pb, k * cells + i))).collect();
        let mut ma = vec![0.; cells];
        let mut mb = vec![0.; cells];
        let mut line = format!("{name:>14}");
        for k in 0..la {
            let (sa, sb) = (&pa[k * cells..(k + 1) * cells], &pb[k * cells..(k + 1) * cells]);
            let r = contrast(sb, &mask) / contrast(sa, &mask) - 1.;
            per_look[k].push(r);
            line += &format!(" {:+5.1}", 100. * r);
            for i in 0..cells {
                if mask[i] {
                    ma[i] += sa[i];
                    mb[i] += sb[i];
                }
            }
        }
        let rm = contrast(&mb, &mask) / contrast(&ma, &mask) - 1.;
        multi.push(rm);
        println!("{line}   all-look mean {:+.1} %", 100. * rm);
    }
    println!("per look: median change in contrast (B vs A, percent) and patches sharper with B");
    for (k, v) in per_look.iter_mut().enumerate() {
        let better = v.iter().filter(|x| **x > 0.).count();
        v.sort_by(f64::total_cmp);
        println!("look {:2}: {:+5.1} %  {}/{}", k + 1, 100. * v[v.len() / 2], better, v.len());
    }
    multi.sort_by(f64::total_cmp);
    println!("all-look mean: median {:+.1} %", 100. * multi[multi.len() / 2]);
    Ok(())
}
