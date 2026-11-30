//! Explain per-site residual Doppler drift by surface position offsets.
//!
//! fit-site-offsets ROOT OUT_H5 PATCH_H5=DRIFT_H5...
//! The common (median over sites) Doppler error per look is removed first. A site whose
//! scatterers lie at an offset dp from the surface used for imaging shows a residual
//! Doppler error df_k = fc <dg/dt>_k . dp, with g the delay gradient (s/km) at the site and
//! <.>_k the Hann average over look k. Two fits are reported:
//!   per site: a free 3-D offset (east, north, up) per site, 3 sigma outlier rejection;
//!   global:   one small rotation eps of the lunar body frame, dp = eps x r, for all sites;
//!   planar:   per look, df = c + alpha x + beta y over sites, with (x, y) the site position
//!             on the sky plane (perpendicular to the mid-observation line of sight, km).
//!             The planar model is written per site as a Doppler correction series.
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
const FC: f64 = 440e6;
type V = [f64; 3];

fn add(a: V, b: V, s: f64) -> V {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Solve the least-squares problem rows . x = y for 3 unknowns with a tiny ridge.
fn lsq3(rows: &[(V, f64)]) -> V {
    let mut a = [[0.; 3]; 3];
    let mut b = [0.; 3];
    for (r, y) in rows {
        for i in 0..3 {
            b[i] += r[i] * y;
            for j in 0..3 {
                a[i][j] += r[i] * r[j];
            }
        }
    }
    let tr = (a[0][0] + a[1][1] + a[2][2]).max(1e-300);
    for i in 0..3 {
        a[i][i] += 1e-9 * tr;
    }
    // Cramer's rule.
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    let mut x = [0.; 3];
    for k in 0..3 {
        let mut m = a;
        for i in 0..3 {
            m[i][k] = b[i];
        }
        x[k] = det(m) / d;
    }
    x
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: fit-site-offsets ROOT OUT_H5 PATCH_H5=DRIFT_H5...");
    let root = Path::new(&a[1]);
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6;
    let raw = read_vec(&hdf5::File::open(root.join("sector-states.h5"))?, "frames")?;
    ensure!(raw.len() == 24 * 13 * 36);
    let blocks: Vec<Vec<Frame>> = raw
        .chunks_exact(13 * 36)
        .map(|b| b.chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }).collect())
        .collect();

    struct Site {
        name: String,
        r: V,
        basis: [V; 3],
        df: Vec<f64>,
        t: Vec<f64>,
        gdot: Vec<V>, // Hann-averaged dg/dt per look in body frame (s/km/s)
    }
    let mut sites = Vec::new();
    for spec in &a[3..] {
        let (patch, drift) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected PATCH=DRIFT"))?;
        let h = hdf5::File::open(patch)?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let utc = read_vec(&h, "utc_look_start_end_s")?;
        let d = hdf5::File::open(drift)?;
        let df = read_vec(&d, "doppler_error_hz")?;
        let (lon, lat) = (c[0].to_radians(), c[1].to_radians());
        let up = [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()];
        let east = [-lon.sin(), lon.cos(), 0.];
        let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
        let r = up.map(|u| R * u);
        // Body-frame delay gradient Chebyshev per block (central differences, 1 km).
        let coef: Vec<[Vec<f64>; 3]> = blocks
            .iter()
            .map(|fr| {
                [0, 1, 2].map(|k| {
                    let mut e = [0.; 3];
                    e[k] = 1.;
                    fit(&fr.iter().map(|f| (f.delay(add(r, e, 1.)) - f.delay(add(r, e, -1.))) / 2.).collect::<Vec<_>>())
                })
            })
            .collect();
        let g = |t: f64| -> V {
            let b = ((t / 600.) as usize).min(23);
            let x = ((t - 600. * b as f64 - 300.) / 300.).clamp(-1., 1.);
            [0, 1, 2].map(|k| eval(&coef[b][k], x))
        };
        let looks = utc.len() / 2;
        let mut gdot = Vec::new();
        let mut tc = Vec::new();
        for k in 0..looks {
            let (t0, t1) = (utc[2 * k] - epoch, utc[2 * k + 1] - epoch);
            let (mut acc, mut sw) = ([0.; 3], 0.);
            for i in 0..=120 {
                let t = t0 + (t1 - t0) * i as f64 / 120.;
                let w = 0.5 - 0.5 * (std::f64::consts::TAU * (t - t0) / (t1 - t0)).cos();
                let gd = [0, 1, 2].map(|j| (g(t + 5.)[j] - g(t - 5.)[j]) / 10.);
                acc = add(acc, gd, w);
                sw += w;
            }
            gdot.push(acc.map(|v| v / sw));
            tc.push(0.5 * (t0 + t1));
        }
        let name = Path::new(drift).file_stem().map(|s| s.to_string_lossy().replace(".drift", "")).unwrap_or_default();
        sites.push(Site { name, r, basis: [east, north, up], df, t: tc, gdot });
    }
    let nl = sites[0].df.len();
    ensure!(sites.iter().all(|s| s.df.len() == nl), "sites have different looks");
    let median: Vec<f64> = (0..nl)
        .map(|k| {
            let mut v: Vec<f64> = sites.iter().map(|s| s.df[k]).collect();
            v.sort_by(f64::total_cmp);
            let m = v.len();
            if m % 2 == 1 { v[m / 2] } else { 0.5 * (v[m / 2 - 1] + v[m / 2]) }
        })
        .collect();

    // Per-site offsets with iterative 3-sigma rejection.
    println!("{:>18}  {:>8} {:>8} {:>8}  {:>9} {:>9}  used", "site", "dE_km", "dN_km", "dU_km", "rms_mHz", "fit_mHz");
    let mut keep: Vec<Vec<bool>> = sites.iter().map(|_| vec![true; nl]).collect();
    let mut offsets = Vec::new();
    for (si, s) in sites.iter().enumerate() {
        let resid: Vec<f64> = (0..nl).map(|k| s.df[k] - median[k]).collect();
        let mut x = [0.; 3];
        for _ in 0..4 {
            let rows: Vec<(V, f64)> = (0..nl)
                .filter(|&k| keep[si][k])
                .map(|k| (s.basis.map(|b| FC * dot(s.gdot[k], b)), resid[k]))
                .collect();
            x = lsq3(&rows);
            let e: Vec<f64> = (0..nl).map(|k| resid[k] - FC * dot(s.gdot[k], add(add(s.basis[0].map(|v| v * x[0]), s.basis[1], x[1]), s.basis[2], x[2]))).collect();
            let mut absd: Vec<f64> = (0..nl).filter(|&k| keep[si][k]).map(|k| e[k].abs()).collect();
            absd.sort_by(f64::total_cmp);
            let mad = absd[absd.len() / 2].max(1e-5);
            for k in 0..nl {
                keep[si][k] = e[k].abs() < 3. * 1.4826 * mad;
            }
        }
        let dp = add(add(s.basis[0].map(|v| v * x[0]), s.basis[1], x[1]), s.basis[2], x[2]);
        let rms = |f: &dyn Fn(usize) -> f64| ((0..nl).filter(|&k| keep[si][k]).map(|k| f(k).powi(2)).sum::<f64>() / keep[si].iter().filter(|&&b| b).count() as f64).sqrt();
        let before = rms(&|k| resid[k]);
        let after = rms(&|k| resid[k] - FC * dot(s.gdot[k], dp));
        println!(
            "{:>18}  {:8.3} {:8.3} {:8.3}  {:9.3} {:9.3}  {}/{}",
            s.name, x[0], x[1], x[2], before * 1e3, after * 1e3, keep[si].iter().filter(|&&b| b).count(), nl
        );
        offsets.push(x);
    }

    // Global rotation: df = fc gdot . (eps x r) = fc eps . (r x gdot).
    let rows: Vec<(V, f64)> = sites
        .iter()
        .enumerate()
        .flat_map(|(si, s)| {
            let keep = &keep;
            let median = &median;
            (0..nl).filter(move |&k| keep[si][k]).map(move |k| (cross(s.r, s.gdot[k]).map(|v| FC * v), s.df[k] - median[k]))
        })
        .collect();
    let eps = lsq3(&rows);
    let (mut b2, mut a2) = (0., 0.);
    for (row, y) in &rows {
        b2 += y * y;
        a2 += (y - dot(*row, eps)).powi(2);
    }
    let n = rows.len() as f64;
    println!(
        "global rotation eps = ({:.3}, {:.3}, {:.3}) mrad, |eps| = {:.3} mrad ({:.2} arcmin); rms {:.3} -> {:.3} mHz over {} site-looks",
        eps[0] * 1e3, eps[1] * 1e3, eps[2] * 1e3,
        dot(eps, eps).sqrt() * 1e3, dot(eps, eps).sqrt().to_degrees() * 60.,
        (b2 / n).sqrt() * 1e3, (a2 / n).sqrt() * 1e3, rows.len()
    );
    // Planar per-look model across the disk, robust to outlier looks via the per-site masks.
    let mid = &blocks[12][6];
    let los = {
        let v = mid.view();
        let n = dot(v, v).sqrt();
        v.map(|x| x / n)
    };
    let ex = {
        let z = [0., 0., 1.];
        let c = cross(z, los);
        let n = dot(c, c).sqrt();
        c.map(|x| x / n)
    };
    let ey = cross(los, ex);
    let sky: Vec<(f64, f64)> = sites.iter().map(|s| (dot(s.r, ex), dot(s.r, ey))).collect();
    let mut planar = vec![[0.; 3]; nl];
    let (mut before, mut after, mut count) = (0., 0., 0.);
    let mut site_fit = vec![vec![0.; nl]; sites.len()];
    for k in 0..nl {
        let rows: Vec<(V, f64)> = sites
            .iter()
            .enumerate()
            .filter(|(si, _)| keep[*si][k])
            .map(|(si, s)| ([1., sky[si].0 / 1000., sky[si].1 / 1000.], s.df[k] - median[k]))
            .collect();
        let p = lsq3(&rows);
        planar[k] = p;
        for (si, s) in sites.iter().enumerate() {
            let model = p[0] + p[1] * sky[si].0 / 1000. + p[2] * sky[si].1 / 1000.;
            site_fit[si][k] = model;
            if keep[si][k] {
                let y = s.df[k] - median[k];
                before += y * y;
                after += (y - model).powi(2);
                count += 1.;
            }
        }
    }
    println!("planar per-look model: rms {:.3} -> {:.3} mHz over {} site-looks", (before / count).sqrt() * 1e3, (after / count).sqrt() * 1e3, count);
    println!("{:>18}  {:>8} {:>8}  {:>9} {:>9}", "site", "x_km", "y_km", "rms_mHz", "after_mHz");
    for (si, s) in sites.iter().enumerate() {
        let n = keep[si].iter().filter(|&&b| b).count() as f64;
        let b: f64 = (0..nl).filter(|&k| keep[si][k]).map(|k| (s.df[k] - median[k]).powi(2)).sum();
        let a2: f64 = (0..nl).filter(|&k| keep[si][k]).map(|k| (s.df[k] - median[k] - site_fit[si][k]).powi(2)).sum();
        println!("{:>18}  {:8.0} {:8.0}  {:9.3} {:9.3}", s.name, sky[si].0, sky[si].1, (b / n).sqrt() * 1e3, (a2 / n).sqrt() * 1e3);
    }
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "planar_c_alpha_beta_hz_per_1000km", &planar.iter().flatten().copied().collect::<Vec<_>>())?;
    save_vec(&f, "sky_axes_x_y", &[ex, ey].iter().flatten().copied().collect::<Vec<_>>())?;
    save_vec(&f, "site_offsets_east_north_up_km", &offsets.iter().flatten().copied().collect::<Vec<_>>())?;
    save_vec(&f, "global_rotation_rad", &eps)?;
    save_vec(&f, "median_doppler_error_hz", &median)?;
    save_vec(&f, "look_centre_s", &sites[0].t)?;
    text(&f, "sites", &sites.iter().map(|s| s.name.clone()).collect::<Vec<_>>().join(", "))?;
    Ok(())
}
