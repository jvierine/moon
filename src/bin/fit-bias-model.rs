//! Fit physical bias models to absolute (LROC-registered) delay and Doppler errors.
//!
//! fit-bias-model ROOT PATCH_H5=SHIFTS_H5...
//! For each site and look the measured errors are
//!   delay   dtau = s_range * range_delay_s_per_km
//!   Doppler df   = -doppler_rate * s_cross / (2 pi).
//! Geometry of the site centre (sphere point) from the cached frames gives the Hann-averaged
//! two-way delay rate tdot, its rate tddot and the incidence cosine mu per look. Models:
//!   Doppler: df   = c_f + dF * tdot - dt * fc * tddot         (offset, carrier error, time tag)
//! A time-tag error dt (true delay = model delay at t + dt) leaves exp(-i 2 pi fc tdot dt) after
//! compensation, a Doppler error of -fc tddot dt, and a delay error tdot dt.
//!   delay:   dtau = c_t + dt * tdot + (2 / c) dR * mu          (offset, time tag, radius)
//! Each is fitted by least squares over all site-looks; nested sub-models are reported too.
//! Constancy: the night is split into three windows of looks; the Doppler fit then has one
//! common offset and one time tag per window, the delay fit one offset per window plus a
//! common radius term. A per-look table (UTC, site, tdot, tddot, df, dtau) follows.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    *,
};
use std::path::Path;

#[path = "patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

const R: f64 = 1737.4;
const C_KM: f64 = 299_792.458;

/// Least squares with k unknowns via normal equations and Gaussian elimination.
fn lsq(rows: &[(Vec<f64>, f64)]) -> (Vec<f64>, f64) {
    let k = rows[0].0.len();
    let mut a = vec![vec![0.; k + 1]; k];
    for (x, y) in rows {
        for i in 0..k {
            for j in 0..k {
                a[i][j] += x[i] * x[j];
            }
            a[i][k] += x[i] * y;
        }
    }
    for c in 0..k {
        let p = (c..k).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap();
        a.swap(c, p);
        for r in 0..k {
            if r != c {
                let f = a[r][c] / a[c][c];
                for j in c..=k {
                    a[r][j] -= f * a[c][j];
                }
            }
        }
    }
    let p: Vec<f64> = (0..k).map(|i| a[i][k] / a[i][i]).collect();
    let rms = (rows.iter().map(|(x, y)| (y - x.iter().zip(&p).map(|(a, b)| a * b).sum::<f64>()).powi(2)).sum::<f64>() / rows.len() as f64).sqrt();
    (p, rms)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: fit-bias-model ROOT PATCH_H5=SHIFTS_H5...");
    let root = Path::new(&a[1]);
    let exp = Experiment::open(root)?;
    frame::set_ipp(exp.ipp_s);
    let (epoch, fc, nblock) = (exp.epoch, exp.carrier_hz, exp.blocks());
    let raw = read_vec(&hdf5::File::open(root.join("sector-states.h5"))?, "frames")?;
    let blocks: Vec<Vec<Frame>> = raw
        .chunks_exact(13 * 36)
        .map(|b| b.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect())
        .collect();
    let mut drows = Vec::new(); // (tdot, tddot, measured df)
    let mut meta = Vec::new(); // (look index, mid UTC, site)
    let mut trows = Vec::new(); // (tdot, mu, measured dtau)
    for spec in &a[2..] {
        let (patch, shifts) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected PATCH=SHIFTS"))?;
        let p = hdf5::File::open(patch)?;
        let s = hdf5::File::open(shifts)?;
        let c = read_vec(&p, "centre_lon_lat_deg")?;
        let utc = read_vec(&p, "utc_look_start_end_s")?;
        let delay = read_vec(&p, "range_delay_s_per_km")?;
        let rate = read_vec(&p, "doppler_rate_rad_per_km_s")?;
        let sr = read_vec(&s, "shift_range_km")?;
        let sc = read_vec(&s, "shift_cross_km")?;
        let (lon, lat) = (c[0].to_radians(), c[1].to_radians());
        let x = [R * lat.cos() * lon.cos(), R * lat.cos() * lon.sin(), R * lat.sin()];
        let tau: Vec<Vec<f64>> = blocks.iter().map(|fr| fit(&fr.iter().map(|f| f.delay(x)).collect::<Vec<_>>())).collect();
        let mu: Vec<Vec<f64>> = blocks.iter().map(|fr| fit(&fr.iter().map(|f| f.incidence_cos(x)).collect::<Vec<_>>())).collect();
        let at = |c: &Vec<Vec<f64>>, t: f64| {
            let b = ((t / 600.) as usize).min(nblock - 1);
            eval(&c[b], ((t - 600. * b as f64 - 300.) / 300.).clamp(-1., 1.))
        };
        for k in 0..sr.len() {
            let (t0, t1) = (utc[2 * k] - epoch, utc[2 * k + 1] - epoch);
            let (mut v, mut acc, mut m, mut sw) = (0., 0., 0., 0.);
            for i in 0..=120 {
                let t = t0 + (t1 - t0) * i as f64 / 120.;
                let w = 0.5 - 0.5 * (std::f64::consts::TAU * (t - t0) / (t1 - t0)).cos();
                let h = 2.;
                v += w * (at(&tau, t + h) - at(&tau, t - h)) / (2. * h);
                acc += w * (at(&tau, t + h) - 2. * at(&tau, t) + at(&tau, t - h)) / (h * h);
                m += w * at(&mu, t);
                sw += w;
            }
            drows.push((v / sw, acc / sw, -rate[k] * sc[k] / std::f64::consts::TAU));
            trows.push((v / sw, m / sw, sr[k] * delay[k]));
            meta.push((k, 0.5 * (utc[2 * k] + utc[2 * k + 1]), Path::new(patch).file_stem().unwrap().to_string_lossy().to_string()));
        }
    }
    let n = drows.len();
    println!("{n} site-looks");
    let rms0 = |y: &[f64]| (y.iter().map(|v| v * v).sum::<f64>() / y.len() as f64).sqrt();
    let dy: Vec<f64> = drows.iter().map(|r| r.2).collect();
    println!("Doppler: rms about zero {:.3} mHz", rms0(&dy) * 1e3);
    for (label, cols) in [
        ("offset only", vec![0]),
        ("offset + carrier error", vec![0, 1]),
        ("offset + time tag", vec![0, 2]),
        ("offset + carrier + time tag", vec![0, 1, 2]),
    ] {
        let rows: Vec<(Vec<f64>, f64)> = drows
            .iter()
            .map(|&(v, acc, y)| (cols.iter().map(|&c| [1., v, -fc * acc][c]).collect(), y))
            .collect();
        let (p, rms) = lsq(&rows);
        let mut s = String::new();
        for (&c, v) in cols.iter().zip(&p) {
            s += &match c {
                0 => format!(" c_f = {:.3} mHz", v * 1e3),
                1 => format!(" dF = {:.1} Hz", v),
                _ => format!(" dt = {:.4} s", v),
            };
        }
        println!("  {label:30} rms {:.3} mHz:{s}", rms * 1e3);
    }
    let ty: Vec<f64> = trows.iter().map(|r| r.2).collect();
    println!("delay: rms about zero {:.3} us", rms0(&ty) * 1e6);
    for (label, cols) in [
        ("offset only", vec![0]),
        ("offset + time tag", vec![0, 1]),
        ("offset + radius", vec![0, 2]),
        ("offset + time tag + radius", vec![0, 1, 2]),
    ] {
        let rows: Vec<(Vec<f64>, f64)> = trows
            .iter()
            .map(|&(v, m, y)| (cols.iter().map(|&c| [1., v, 2. * m / C_KM][c]).collect(), y))
            .collect();
        let (p, rms) = lsq(&rows);
        let mut s = String::new();
        for (&c, v) in cols.iter().zip(&p) {
            s += &match c {
                0 => format!(" c_t = {:.3} us", v * 1e6),
                1 => format!(" dt = {:.4} s", v),
                _ => format!(" dR = {:.3} km", v),
            };
        }
        println!("  {label:30} rms {:.3} us:{s}", rms * 1e6);
    }
    let nl = meta.iter().map(|m| m.0).max().unwrap() + 1;
    let win = |k: usize| (3 * k / nl).min(2);
    let rows: Vec<(Vec<f64>, f64)> = drows
        .iter()
        .zip(&meta)
        .map(|(&(_, acc, y), m)| ((0..4).map(|c| if c == 0 { 1. } else if c - 1 == win(m.0) { -fc * acc } else { 0. }).collect(), y))
        .collect();
    let (p, rms) = lsq(&rows);
    println!("Doppler, common offset and one time tag per third of the night: rms {:.3} mHz, c_f = {:.3} mHz", rms * 1e3, p[0] * 1e3);
    let rows: Vec<(Vec<f64>, f64)> = trows
        .iter()
        .zip(&meta)
        .map(|(&(_, mu, y), m)| ((0..4).map(|c| if c == 3 { 2. * mu / C_KM } else if c == win(m.0) { 1. } else { 0. }).collect(), y))
        .collect();
    let (q, rmsq) = lsq(&rows);
    println!("delay, one offset per third of the night plus radius: rms {:.3} us, dR = {:.3} km", rmsq * 1e6, q[3]);
    for w in 0..3 {
        let ks: Vec<usize> = (0..nl).filter(|&k| win(k) == w).collect();
        let stamp = |k: usize| meta.iter().find(|m| m.0 == k).map(|m| lunar_sar::stamp(m.1)[11..16].to_string()).unwrap();
        let tddot: Vec<f64> = drows.iter().zip(&meta).filter(|(_, m)| win(m.0) == w).map(|(r, _)| r.1).collect();
        println!(
            "  looks {:2}-{:2} (mid {}-{}): dt = {:+.4} s   c_t = {:.3} us   mean fc*tddot = {:.4} Hz/s",
            ks[0] + 1, ks[ks.len() - 1] + 1, stamp(ks[0]), stamp(ks[ks.len() - 1]), p[w + 1], q[w] * 1e6,
            fc * tddot.iter().sum::<f64>() / tddot.len() as f64
        );
    }
    println!("per look: mid UTC, site, tdot (us/s), fc*tddot (Hz/s), df (mHz), dtau (us)");
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| meta[i].1.total_cmp(&meta[j].1).then(meta[i].2.cmp(&meta[j].2)));
    for i in order {
        println!(
            "  {} {:18} {:+8.4} {:+8.4} {:+8.2} {:+7.2}",
            &lunar_sar::stamp(meta[i].1)[11..19], meta[i].2, drows[i].0 * 1e6, fc * drows[i].1, drows[i].2 * 1e3, trows[i].2 * 1e6
        );
    }
    Ok(())
}
