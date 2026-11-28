//! Per-facet two-way SPICE phase histories for a twenty-minute full-disk mosaic.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, spice::*, *};
use std::path::Path;
fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn power(c: &[f64]) -> Vec<f64> {
    let n = c.len();
    let mut a = vec![0.; n];
    let mut t0 = vec![0.; n];
    t0[0] = 1.;
    let mut t1 = vec![0.; n];
    t1[1] = 1.;
    for j in 0..n {
        let t = if j == 0 {
            t0.clone()
        } else if j == 1 {
            t1.clone()
        } else {
            let mut t = vec![0.; n];
            for k in 1..n {
                t[k] = 2. * t1[k - 1];
            }
            for k in 0..n {
                t[k] -= t0[k];
            }
            t0 = t1;
            t1 = t.clone();
            t
        };
        for k in 0..n {
            a[k] += c[j] * t[k];
        }
    }
    a
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let out = p.join("full-20m");
    std::fs::create_dir_all(&out)?;
    let s = Spice::new(
        a.get(2).map(String::as_str).unwrap_or(
            "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",
        ),
        &p.join("kernels"),
        "de442s.bsp",
    )?;
    let h = hdf5::File::open(p.join("focused-hour/geometry.h5"))?;
    let ext = read_vec(&h, "utc_extent_s")?;
    let centre = read_vec(&h, "centre_delay_coefficients")?;
    let mid = (ext[0] + ext[1]) / 2.;
    let e = s.et(mid)?;
    let view = |t: f64| -> Result<V> {
        let rx = s.site(t)?;
        let mut tb = t - 1.2;
        let mut moon = [0.; 3];
        for _ in 0..5 {
            moon = s.position("MOON", tb)?;
            tb = t - norm(sub(rx, moon)) / LIGHT;
        }
        let mut tx = tb - 1.2;
        for _ in 0..5 {
            tx = tb - norm(sub(s.site(tx)?, moon)) / LIGHT;
        }
        s.rotate(
            "J2000",
            "MOON_ME",
            tb,
            sub(mul(add(rx, s.site(tx)?), 0.5), moon),
        )
    };
    let obs = view(e)?;
    let d = norm(obs);
    let u = unit(obs);
    let ud = mul(sub(unit(view(e + 1.)?), unit(view(e - 1.)?)), 0.5);
    let ed = unit(ud);
    let mut north = unit(cross(u, ed));
    if north[2] < 0. {
        north = mul(north, -1.)
    }
    let dd = (eval(&centre, 0.5 / 1800.) - eval(&centre, -0.5 / 1800.)) * LIGHT / 2.;
    let nr = 1734usize;
    let nf = 2401usize;
    let tr = 10usize;
    let tf = 5usize;
    let rt = (nr + tr - 1) / tr;
    let ft = (nf + tf - 1) / tf;
    let radius = 1737.4;
    let point = |r: f64, f: f64, branch: usize| -> Option<V> {
        let range = d + r;
        let z = (d * d + radius * radius - range * range) / (2. * d);
        if z < radius * radius / d || z > radius {
            return None;
        }
        let base = -2. * 440e6 / LIGHT * dd * ((d - z) / range - 1.);
        let x = (f - base) / (2. * 440e6 / LIGHT * d / range * norm(ud));
        let y2 = radius * radius - z * z - x * x;
        if y2 < 0. {
            return None;
        }
        Some(add(
            mul(u, z),
            add(
                mul(ed, x),
                mul(north, y2.sqrt() * if branch == 0 { 1. } else { -1. }),
            ),
        ))
    };
    let nd = nodes(7);
    let ets: Vec<_> = nd.iter().map(|q| s.et(mid + 600. * q).unwrap()).collect();
    let mut coeff = vec![f32::NAN; 2 * rt * ft * 6];
    let mut valid = 0;
    let mut maxerr = 0f64;
    let mut maxfacet = 0f64;
    for branch in 0..2 {
        for ir in 0..rt {
            for jf in 0..ft {
                let r = -1737. + (ir * tr) as f64 + 4.5;
                let f = -6. + ((jf * tf) as f64 + 2.) * 0.005;
                let xyz = point(r, f, branch).or_else(|| {
                    [-4.5, 4.5]
                        .iter()
                        .flat_map(|dr| [-0.01, 0.01].iter().map(move |df| (*dr, *df)))
                        .find_map(|(dr, df)| point(r + dr, f + df, branch))
                });
                let Some(xyz) = xyz else { continue };
                let samples: Vec<_> = nd
                    .iter()
                    .zip(&ets)
                    .map(|(q, e)| s.surface(*e, xyz).unwrap() - eval(&centre, *q / 3.))
                    .collect();
                let cb = fit(&samples);
                let pw = power(&cb);
                let index = ((branch * rt + ir) * ft + jf) * 6;
                coeff[index] = (-440e6 * pw[1] / 600.) as f32;
                for j in 2..7 {
                    coeff[index + j - 1] = (440e6 * pw[j]) as f32;
                }
                if valid % 20 == 0 {
                    for q in [-0.83, 0.37] {
                        let truth = s.surface(s.et(mid + 600. * q)?, xyz)? - eval(&centre, q / 3.);
                        maxerr = maxerr
                            .max((eval(&cb, q) - truth).abs() * 440e6 * 2. * std::f64::consts::PI);
                    }
                    for (dr, df) in [(-4.5, -0.01), (4.5, 0.01), (-4.5, 0.01), (4.5, -0.01)] {
                        if let Some(v) = point(r + dr, f + df, branch) {
                            let z: Vec<_> = nd
                                .iter()
                                .zip(&ets)
                                .map(|(q, e)| s.surface(*e, v).unwrap() - eval(&centre, *q / 3.))
                                .collect();
                            let pp = power(&fit(&z));
                            for q in [-1f64, -0.5, 0.5, 1.] {
                                let difference: f64 =
                                    (2..7).map(|j| (pp[j] - pw[j]) * q.powi(j as i32)).sum();
                                maxfacet = maxfacet
                                    .max(difference.abs() * 440e6 * 2. * std::f64::consts::PI);
                            }
                        }
                    }
                }
                valid += 1;
            }
        }
        println!("branch {branch}: {valid} facets so far");
    }
    ensure!(
        maxerr < 0.15,
        "facet phase interpolation holdout {maxerr} rad"
    );
    let h = hdf5::File::create(out.join("facets.h5"))?;
    h.new_dataset::<f32>()
        .shape((2, rt, ft, 6))
        .deflate(4)
        .create("phase_coefficients")?
        .write_raw(&coeff)?;
    for (k, v) in [
        (
            "grid",
            vec![
                nr as f64, nf as f64, -1737., 1., -6., 0.005, tr as f64, tf as f64,
            ],
        ),
        ("utc_extent_s", vec![mid - 600., mid + 600.]),
        ("observer_unit", u.to_vec()),
        ("doppler_axis", ed.to_vec()),
        ("branch_north", north.to_vec()),
        ("observer_unit_rate", ud.to_vec()),
        ("distance_and_rate_km", vec![d, dd]),
        ("validation", vec![maxerr, valid as f64, maxfacet]),
    ] {
        save_vec(&h, k, &v)?;
    }
    text(&h,"phase_definition","columns: midpoint Doppler Hz, nonlinear phase coefficients for x^2..x^6 in cycles, x=(UTC-mid)/600. Constant and linear phase removed from correction; range migration derives from full delay history. Facets overlap and are power-mosaicked. Invalid facets are NaN.")?;
    text(&h,"model","DE442s with DE440 MOON_ME orientation; finite-range spherical initial facet coordinates; separate uplink/downlink SPICE phase histories; no DEM")?;
    text(&h, "processing", include_str!("full-map-geometry.rs"))?;
    println!("{valid} valid facets; maximum sampled phase holdout {maxerr} rad; within-facet nonlinear phase difference {maxfacet} rad");
    Ok(())
}
