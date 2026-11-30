//! Register every look of a patch product to LROC WAC and optionally lock it in place.
//!
//! register-lroc PATCH_H5 LROC_H5 OUT_H5 [--window E0 E1 N0 N1] [--max-shift CELLS]
//!     [--sigma CELLS] [--apply LOCKED_H5]
//! Radar dB power and LROC DN are each reduced to a smoothed gradient-magnitude (edge) map,
//! because radar and the low-sun optical mosaic can render the same slope with opposite
//! contrast while crater rims coincide. The shift maximising the normalised cross-correlation
//! of the edge maps (integer search, parabolic sub-cell refinement) is the look's displacement
//! from LROC: a radar feature at LROC position p appears at p + shift. --apply writes a copy
//! of the product with every look resampled (bilinear, linear power) by minus its shift.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};

fn blur(x: &[f64], n: usize, sigma: f64) -> Vec<f64> {
    let r = (3. * sigma).ceil() as i64;
    let k: Vec<f64> = (-r..=r).map(|i| (-(i * i) as f64 / (2. * sigma * sigma)).exp()).collect();
    let pass = |src: &[f64], horizontal: bool| -> Vec<f64> {
        let mut out = vec![0.; n * n];
        for j in 0..n {
            for i in 0..n {
                let (mut s, mut w) = (0., 0.);
                for (t, kv) in (-r..=r).zip(&k) {
                    let (ii, jj) = if horizontal { (i as i64 + t, j as i64) } else { (i as i64, j as i64 + t) };
                    if (0..n as i64).contains(&ii) && (0..n as i64).contains(&jj) {
                        s += kv * src[jj as usize * n + ii as usize];
                        w += kv;
                    }
                }
                out[j * n + i] = s / w;
            }
        }
        out
    };
    pass(&pass(x, true), false)
}

/// Smoothed gradient magnitude with NaN filled by the finite mean.
fn edges(x: &[f64], n: usize, sigma: f64) -> Vec<f64> {
    let finite: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let mean = finite.iter().sum::<f64>() / finite.len().max(1) as f64;
    let filled: Vec<f64> = x.iter().map(|v| if v.is_finite() { *v } else { mean }).collect();
    let s = blur(&filled, n, sigma);
    let mut g = vec![0.; n * n];
    for j in 1..n - 1 {
        for i in 1..n - 1 {
            let gx = s[j * n + i + 1] - s[j * n + i - 1];
            let gy = s[(j + 1) * n + i] - s[(j - 1) * n + i];
            g[j * n + i] = gx.hypot(gy);
        }
    }
    g
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str, k: usize| -> Option<Vec<String>> {
        a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 1 + k).skip(1).collect())
    };
    let window: Option<Vec<f64>> = take("--window", 4).map(|v| v.iter().map(|s| s.parse().unwrap()).collect());
    let max_shift: i64 = take("--max-shift", 1).map(|v| v[0].parse().unwrap()).unwrap_or(16);
    let sigma: f64 = take("--sigma", 1).map(|v| v[0].parse().unwrap()).unwrap_or(1.5);
    let apply: Option<String> = take("--apply", 1).map(|v| v[0].clone());
    ensure!(a.len() == 4, "usage: register-lroc PATCH_H5 LROC_H5 OUT_H5 [--window E0 E1 N0 N1] [--max-shift C] [--sigma C] [--apply LOCKED_H5]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let power = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let axis = read_vec(&h, "range_axis_east_north").ok();
    let l = hdf5::File::open(&a[2])?;
    let lroc = l.dataset("lroc_wac")?.read_raw::<f64>()?;
    ensure!(lroc.len() == n * n && read_vec(&l, "east_km")? == east, "LROC grid differs from the patch grid");
    let le = edges(&lroc, n, sigma);
    let inside = |i: usize, j: usize| match &window {
        Some(w) => east[i] >= w[0] && east[i] <= w[1] && east[j] >= w[2] && east[j] <= w[3],
        None => true,
    };
    let margin = (max_shift + 2) as usize;
    let ncc = |re: &[f64], dx: i64, dy: i64| -> f64 {
        let (mut c, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0., 0., 0., 0., 0., 0.);
        for j in margin..n - margin {
            for i in margin..n - margin {
                if !inside(i, j) {
                    continue;
                }
                let u = re[((j as i64 + dy) as usize) * n + (i as i64 + dx) as usize];
                let v = le[j * n + i];
                c += 1.;
                sx += u;
                sy += v;
                sxx += u * u;
                syy += v * v;
                sxy += u * v;
            }
        }
        (sxy / c - sx / c * sy / c) / ((sxx / c - (sx / c).powi(2)) * (syy / c - (sy / c).powi(2))).sqrt()
    };
    let db: Vec<f64> = power.iter().map(|&v| if v.is_finite() && v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
    let mut rows = Vec::new();
    println!("look  shift_e_km  shift_n_km  range_km  cross_km  peak_ncc");
    for k in 0..looks {
        let re = edges(&db[k * n * n..(k + 1) * n * n], n, sigma);
        let mut best = (0, 0, f64::MIN);
        for dy in -max_shift..=max_shift {
            for dx in -max_shift..=max_shift {
                let c = ncc(&re, dx, dy);
                if c > best.2 {
                    best = (dx, dy, c);
                }
            }
        }
        let (bx, by, c0) = best;
        let par = |m: f64, z: f64, p: f64| {
            let d = m - 2. * z + p;
            if d < 0. { 0.5 * (m - p) / d } else { 0. }
        };
        let fx = if bx.abs() < max_shift { par(ncc(&re, bx - 1, by), c0, ncc(&re, bx + 1, by)) } else { 0. };
        let fy = if by.abs() < max_shift { par(ncc(&re, bx, by - 1), c0, ncc(&re, bx, by + 1)) } else { 0. };
        let (se, sn) = ((bx as f64 + fx) * cell, (by as f64 + fy) * cell);
        let (sr, sc) = match &axis {
            Some(ax) => (se * ax[2 * k] + sn * ax[2 * k + 1], -se * ax[2 * k + 1] + sn * ax[2 * k]),
            None => (f64::NAN, f64::NAN),
        };
        println!("{:4}  {:10.3}  {:10.3}  {:8.3}  {:8.3}  {:8.3}", k + 1, se, sn, sr, sc, c0);
        rows.push([se, sn, sr, sc, c0]);
    }
    let f = hdf5::File::create(&a[3])?;
    for (j, name) in ["shift_east_km", "shift_north_km", "shift_range_km", "shift_cross_km", "peak_ncc"].iter().enumerate() {
        save_vec(&f, name, &rows.iter().map(|r| r[j]).collect::<Vec<_>>())?;
    }
    if let Some(out) = apply {
        let mut locked = vec![f64::NAN; power.len()];
        for k in 0..looks {
            let (sx, sy) = (rows[k][0] / cell, rows[k][1] / cell);
            for j in 0..n {
                for i in 0..n {
                    let (u, v) = (i as f64 + sx, j as f64 + sy);
                    let (i0, j0) = (u.floor(), v.floor());
                    if i0 < 0. || j0 < 0. || i0 as usize + 1 >= n || j0 as usize + 1 >= n {
                        continue;
                    }
                    let (fu, fv) = (u - i0, v - j0);
                    let (i0, j0) = (i0 as usize, j0 as usize);
                    let p = |jj: usize, ii: usize| power[k * n * n + jj * n + ii];
                    locked[k * n * n + j * n + i] = p(j0, i0) * (1. - fu) * (1. - fv) + p(j0, i0 + 1) * fu * (1. - fv) + p(j0 + 1, i0) * (1. - fu) * fv + p(j0 + 1, i0 + 1) * fu * fv;
                }
            }
        }
        let o = hdf5::File::create(&out)?;
        o.new_dataset::<f64>().shape((looks, n, n)).create("normalized_look_power")?.write_raw(&locked)?;
        for name in ["east_km", "north_km", "centre_lon_lat_deg", "utc_look_start_end_s", "range_axis_east_north"] {
            if let Ok(v) = read_vec(&h, name) {
                save_vec(&o, name, &v)?;
            }
        }
        for name in ["surface_model", "power_pooling"] {
            if let Ok(at) = h.attr(name) {
                text(&o, name, &at.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string())?;
            }
        }
        save_vec(&o, "lroc_shift_east_north_km", &rows.iter().flat_map(|r| [r[0], r[1]]).collect::<Vec<_>>())?;
        text(&o, "registration", "Each look resampled by minus its edge-map registration shift against LROC WAC.")?;
    }
    Ok(())
}
