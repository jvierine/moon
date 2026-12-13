//! Fit dwell offsets and pointing gradients to common terrain. Validate on 256 km spatial blocks.
use anyhow::{ensure, Result};
use std::collections::BTreeMap;
const N: usize = 24;
type V = [f64; 3];
fn dot(x: V, y: V) -> f64 {
    x.into_iter().zip(y).map(|(a, b)| a * b).sum()
}
fn data(h: &hdf5::File, s: &str) -> Result<Vec<f64>> {
    Ok(h.dataset(s)?.read_raw()?)
}
fn quant(v: &mut [f64], p: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * p).round() as usize]
}
fn fit(rows: &[Obs], exclude: usize, ch: usize) -> [f64; N] {
    let mut model = [0.; N];
    for _ in 0..7 {
        // A weak zero-centred prior fixes the offset common to both sides of a difference.
        let mut a = [[0.; N + 1]; N];
        for i in 0..N {
            a[i][i] = if i < 12 { 6. } else { 15. };
        }
        for row in rows.iter().filter(|r| r.fold != exclude) {
            let v = &row.v;
            let pred = v.iter().map(|&(i, x)| model[i] * x).sum::<f64>();
            let err = (pred - row.y[ch]).abs();
            let w = row.w / err.max(1.);
            for &(i, x) in v {
                a[i][N] += w * x * row.y[ch];
                for &(j, y) in v {
                    a[i][j] += w * x * y;
                }
            }
        }
        for i in 0..N {
            let t = a[i][i];
            for j in i..=N {
                a[i][j] /= t;
            }
            for k in i + 1..N {
                let m = a[k][i];
                for j in i..=N {
                    a[k][j] -= m * a[i][j];
                }
            }
        }
        for i in (0..N).rev() {
            model[i] = a[i][N] - (i + 1..N).map(|j| a[i][j] * model[j]).sum::<f64>();
        }
    }
    model
}
struct Obs {
    tile: (i32, i32),
    fold: usize,
    v: [(usize, f64); 6],
    y: [f64; 2],
    dist: f64,
    w: f64,
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 4,
        "fast-overlap-gain PAIRED_POWERS_H5 GAIN_MODEL_H5 NEW_OUT_H5"
    );
    let file = hdf5::File::open(&args[1])?;
    let h = hdf5::File::open(&args[2])?;
    let cent = data(&h, "boresight_moon_me")?;
    let axis = data(&h, "plane_east_north_moon_me")?;
    ensure!(
        cent.len() == 36 && axis.len() == 6,
        "unexpected pointing geometry"
    );
    let (s, c) = (-5f64).to_radians().sin_cos();
    let mut pairs = BTreeMap::<(i32, i32, usize, usize), Vec<[f64; 3]>>::new();
    for r in data(&file, "region_xy_dwellpair_max_offset_oc_sc_ratio_db")?.chunks_exact(9) {
        ensure!(
            r.iter().all(|x| x.is_finite())
                && [r[3], r[4]]
                    .iter()
                    .all(|d| d.fract() == 0. && (0.0..12.0).contains(d)),
            "invalid dwell comparison"
        );
        if r[5] <= 1050. {
            pairs
                .entry((r[1] as i32, r[2] as i32, r[3] as usize, r[4] as usize))
                .or_default()
                .push([r[5], r[6], r[7]]);
        }
    }
    let mut counts = BTreeMap::new();
    for &(x, y, _, _) in pairs.keys() {
        *counts.entry((x, y)).or_insert(0usize) += 1;
    }
    let mut rows = Vec::new();
    for ((x, y, a, b), r) in pairs {
        let (xx, yy) = (x as f64, y as f64);
        let rr = (xx * xx + yy * yy) / 1737.4f64.powi(2);
        let k = (1. - rr / 4.).max(0.).sqrt() / 1737.4;
        let pos = [
            (1. - rr / 2.) * c - k * yy * s,
            k * xx,
            (1. - rr / 2.) * s + k * yy * c,
        ];
        let off = |d: usize, i: usize| {
            let del: V = std::array::from_fn(|j| (pos[j] - cent[3 * d + j]) * 1737.4 / 350.);
            dot(del, axis[3 * i..3 * i + 3].try_into().unwrap())
        };
        let v = [
            (a, 1.),
            (b, -1.),
            (12 + a % 6 * 2, off(a, 0)),
            (13 + a % 6 * 2, off(a, 1)),
            (12 + b % 6 * 2, -off(b, 0)),
            (13 + b % 6 * 2, -off(b, 1)),
        ];
        let fold = (x.div_euclid(256) * 19 + y.div_euclid(256) * 37).rem_euclid(5) as usize;
        let med = |i| quant(&mut r.iter().map(|v| v[i]).collect::<Vec<f64>>(), 0.5);
        rows.push(Obs {
            tile: (x, y),
            fold,
            v,
            y: [-med(1), -med(2)],
            dist: r[0][0],
            w: 1. / counts[&(x, y)] as f64,
        });
    }
    let mut checks = Vec::new();
    for fold in 0..5 {
        let m = [fit(&rows, fold, 0), fit(&rows, fold, 1)];
        for r in rows.iter().filter(|r| r.fold == fold) {
            let e: [f64; 2] = std::array::from_fn(|k| {
                r.v.iter().map(|&(i, x)| m[k][i] * x).sum::<f64>() - r.y[k]
            });
            checks.push([
                r.tile.0 as f64,
                r.tile.1 as f64,
                r.dist,
                -r.y[0],
                -r.y[1],
                e[0],
                e[1],
            ]);
        }
    }
    ensure!(!checks.is_empty());
    let o = hdf5::File::create_excl(&args[3])?;
    o.new_dataset::<f64>()
        .shape((checks.len(), 7))
        .create("east_north_dist_oc_sc_before_after")?
        .write_raw(&checks.concat())?;
    let full: [[f64; N]; 2] = std::array::from_fn(|k| fit(&rows, 5, k));
    o.new_dataset::<f64>()
        .shape((2, N))
        .create("relative_gain_db")?
        .write_raw(&full.concat())?;
    lunar_sar::text(&o,"parameters","OC then SC. The first 12 coefficients are pass-major dwell offsets in dB. Each of the six fields then has an east and north slope in dB per 350 projected km. Add these terms to the supplied base gain. An overlap fit constrains relative gain only.")?;
    for (lo, hi) in [(350., 600.), (600., 850.), (850., 1050.)] {
        let mut tiles = BTreeMap::new();
        for r in checks.iter().filter(|r| r[2] >= lo && r[2] < hi) {
            let vals = tiles
                .entry((r[0] as i32, r[1] as i32))
                .or_insert_with(|| std::array::from_fn::<_, 6, _>(|_| Vec::new()));
            for (k, v) in [r[3], r[4], r[3] - r[4], r[5], r[6], r[5] - r[6]]
                .into_iter()
                .enumerate()
            {
                vals[k].push(v.abs());
            }
        }
        if tiles.is_empty() {
            continue;
        }
        print!("{lo}-{hi} km, {} tiles, median/P90 ", tiles.len());
        for k in 0..6 {
            let mut v = tiles
                .values_mut()
                .map(|u| quant(&mut u[k], 0.5))
                .collect::<Vec<_>>();
            print!(" {:.2}/{:.2}", quant(&mut v, 0.5), quant(&mut v, 0.9));
        }
        println!();
    }
    Ok(())
}
