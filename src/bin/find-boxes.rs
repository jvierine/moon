//! Find structure-rich autofocus boxes in the multilook power of a patch product.
//!
//! find-boxes PATCH_H5 OUT_H5 --width KM [--n N] [--window E0 E1 N0 N1] [--min-contrast C]
//! The mean linear power of all looks is formed per cell. Every box of side KM (centres on a
//! half-box grid, at least 90 percent of its cells supported in every look) is scored by the
//! normalised power contrast N sum P^2 / (sum P)^2 of its cells, which is high where crater
//! rims, walls and clusters of bright features sit and near 1 over smooth terrain. The N
//! highest-scoring boxes that do not overlap and whose centres lie inside the window are
//! written as east_km / north_km (same layout as find-points, so autofocus-sharpness --points
//! reads them) with their contrast.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let width = take("--width", 1).map(|v| v[0]);
    let count = take("--n", 1).map(|v| v[0] as usize).unwrap_or(2);
    let window = take("--window", 4).unwrap_or(vec![f64::MIN, f64::MAX, f64::MIN, f64::MAX]);
    let min_c = take("--min-contrast", 1).map(|v| v[0]).unwrap_or(1.2);
    let usage = "usage: find-boxes PATCH_H5 OUT_H5 --width KM [--n N] [--window E0 E1 N0 N1] [--min-contrast C]";
    ensure!(a.len() == 3, "{usage}");
    let width = width.ok_or_else(|| anyhow::anyhow!("{usage}"))?;
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    ensure!(s[2] == n, "square patches only");
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let mean: Vec<f64> = (0..n * n)
        .map(|i| {
            let v: Vec<f64> = (0..looks).map(|k| p[k * n * n + i]).filter(|x| x.is_finite() && *x > 0.).collect();
            if v.len() == looks { v.iter().sum::<f64>() / looks as f64 } else { f64::NAN }
        })
        .collect();
    let side = ((width / cell).round() as usize).max(2);
    ensure!(side < n, "box wider than the patch");
    let step = (side / 2).max(1);
    let mut cand: Vec<(f64, f64, f64)> = Vec::new();
    let mut j0 = 0;
    while j0 + side <= n {
        let mut i0 = 0;
        while i0 + side <= n {
            let (mut s1, mut s2, mut m) = (0., 0., 0usize);
            for j in j0..j0 + side {
                for &v in &mean[j * n + i0..j * n + i0 + side] {
                    if v.is_finite() {
                        s1 += v;
                        s2 += v * v;
                        m += 1;
                    }
                }
            }
            let (x, y) = (0.5 * (east[i0] + east[i0 + side - 1]), 0.5 * (east[j0] + east[j0 + side - 1]));
            if m * 10 >= side * side * 9 && x >= window[0] && x <= window[1] && y >= window[2] && y <= window[3] {
                let c = m as f64 * s2 / (s1 * s1);
                if c >= min_c {
                    cand.push((c, x, y));
                }
            }
            i0 += step;
        }
        j0 += step;
    }
    cand.sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut chosen: Vec<(f64, f64, f64)> = Vec::new();
    let span = side as f64 * cell;
    for c in cand {
        if chosen.iter().all(|d| (d.1 - c.1).abs() >= span || (d.2 - c.2).abs() >= span) {
            chosen.push(c);
            if chosen.len() == count {
                break;
            }
        }
    }
    println!("{} boxes of {:.1} km", chosen.len(), span);
    for (c, x, y) in &chosen {
        println!("  {x:7.2} {y:7.2}  contrast {c:.2}");
    }
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "east_km", &chosen.iter().map(|c| c.1).collect::<Vec<_>>())?;
    save_vec(&f, "north_km", &chosen.iter().map(|c| c.2).collect::<Vec<_>>())?;
    save_vec(&f, "box_contrast", &chosen.iter().map(|c| c.0).collect::<Vec<_>>())?;
    save_vec(&f, "box_width_km", &[span])?;
    save_vec(&f, "centre_lon_lat_deg", &read_vec(&h, "centre_lon_lat_deg")?)?;
    Ok(())
}
