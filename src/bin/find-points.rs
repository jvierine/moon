//! Find isolated bright point-like targets in the multilook power of a patch product.
//!
//! find-points PATCH_H5 OUT_H5 [--n N] [--window E0 E1 N0 N1] [--min-sep-km S] [--min-db D]
//! The mean linear power of all looks is converted to dB; the local background is the median
//! over a 5 km box. Candidates are local maxima whose excess over the background is at least
//! D dB (default 3), at least S km (default 3) from any brighter candidate, inside the window.
//! The N strongest are written as east_km / north_km with their excess.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<f64>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).map(|s| s.parse().unwrap()).collect())
    };
    let count = take("--n", 1).map(|v| v[0] as usize).unwrap_or(30);
    let window = take("--window", 4).unwrap_or(vec![f64::MIN, f64::MAX, f64::MIN, f64::MAX]);
    let sep = take("--min-sep-km", 1).map(|v| v[0]).unwrap_or(3.);
    let min_db = take("--min-db", 1).map(|v| v[0]).unwrap_or(3.);
    ensure!(a.len() == 3, "usage: find-points PATCH_H5 OUT_H5 [--n N] [--window E0 E1 N0 N1] [--min-sep-km S] [--min-db D]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let db: Vec<f64> = (0..n * n)
        .map(|i| {
            let v: Vec<f64> = (0..looks).map(|k| p[k * n * n + i]).filter(|x| x.is_finite() && *x > 0.).collect();
            if v.len() == looks { 10. * (v.iter().sum::<f64>() / looks as f64).log10() } else { f64::NAN }
        })
        .collect();
    let r = (2.5 / cell).round() as i64;
    let mut excess = vec![f64::NAN; n * n];
    let mut buf = Vec::new();
    for j in 0..n {
        for i in 0..n {
            if !db[j * n + i].is_finite() {
                continue;
            }
            buf.clear();
            for dj in -r..=r {
                for di in -r..=r {
                    let (ii, jj) = (i as i64 + di, j as i64 + dj);
                    if (0..n as i64).contains(&ii) && (0..n as i64).contains(&jj) {
                        let v = db[jj as usize * n + ii as usize];
                        if v.is_finite() {
                            buf.push(v);
                        }
                    }
                }
            }
            let mid = buf.len() / 2;
            buf.select_nth_unstable_by(mid, f64::total_cmp);
            excess[j * n + i] = db[j * n + i] - buf[mid];
        }
    }
    let mut cand: Vec<(f64, usize, usize)> = Vec::new();
    for j in 1..n - 1 {
        for i in 1..n - 1 {
            let v = excess[j * n + i];
            let (x, y) = (east[i], east[j]);
            if !v.is_finite() || v < min_db || x < window[0] || x > window[1] || y < window[2] || y > window[3] {
                continue;
            }
            let peak = (-1..=1).all(|dj: i64| (-1..=1).all(|di: i64| {
                let w = excess[((j as i64 + dj) as usize) * n + (i as i64 + di) as usize];
                !(w > v)
            }));
            if peak {
                cand.push((v, i, j));
            }
        }
    }
    cand.sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut chosen: Vec<(f64, f64, f64)> = Vec::new();
    for (v, i, j) in cand {
        let (x, y) = (east[i], east[j]);
        if chosen.iter().all(|(_, cx, cy)| (cx - x).hypot(cy - y) >= sep) {
            chosen.push((v, x, y));
            if chosen.len() == count {
                break;
            }
        }
    }
    println!("{} point targets", chosen.len());
    for (v, x, y) in &chosen {
        println!("  {x:7.2} {y:7.2}  +{v:.1} dB");
    }
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "east_km", &chosen.iter().map(|c| c.1).collect::<Vec<_>>())?;
    save_vec(&f, "north_km", &chosen.iter().map(|c| c.2).collect::<Vec<_>>())?;
    save_vec(&f, "excess_db", &chosen.iter().map(|c| c.0).collect::<Vec<_>>())?;
    save_vec(&f, "centre_lon_lat_deg", &read_vec(&h, "centre_lon_lat_deg")?)?;
    Ok(())
}
