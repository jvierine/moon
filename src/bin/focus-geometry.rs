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
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let large = a.iter().any(|v| v == "--patch200");
    let dir = p.join(if large {
        "patch-20m-200km"
    } else {
        "focused-hour"
    });
    std::fs::create_dir_all(&dir)?;
    let lib = a
        .get(2)
        .map(String::as_str)
        .unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib");
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-27T19:00:00Z")?.timestamp() as f64;
    let mid = start + 1800.;
    let old = Spice::new(lib, &p.join("kernels"), "de440s.bsp")?;
    let basetimes: Vec<_> = (0..13).map(|k| start + k as f64 * 300.).collect();
    let baseline: Vec<_> = basetimes
        .iter()
        .map(|t| old.echo(old.et(*t).unwrap(), 0).unwrap())
        .collect();
    let s = Spice::new(lib, &p.join("kernels"), "de442s.bsp")?;
    let n = 13;
    let nd = nodes(n);
    let times: Vec<_> = nd.iter().map(|x| mid + 1800. * x).collect();
    let ets: Vec<_> = times.iter().map(|t| s.et(*t).unwrap()).collect();
    let reference = if large {
        Some(read_vec(
            &hdf5::File::open(p.join("focused-hour/geometry.h5"))?,
            "centre_delay_coefficients",
        )?)
    } else {
        None
    };
    let centres: Vec<_> = ets
        .iter()
        .zip(&nd)
        .map(|(e, q)| {
            if let Some(ref c) = reference {
                eval(c, *q)
            } else {
                s.echo(*e, 0).unwrap()
            }
        })
        .collect();
    let centre = fit(&centres);
    let et = s.et(mid)?;
    let view = |t: f64| -> Result<V> {
        let tb = t - 1.2;
        Ok(unit(s.rotate(
            "J2000",
            "MOON_ME",
            tb,
            sub(s.site(t)?, s.position("MOON", tb)?),
        )?))
    };
    let u = view(et)?;
    let du = unit(sub(view(et + 1.)?, view(et - 1.)?));
    let mut north = unit(cross(u, du));
    if north[2] < 0. {
        north = mul(north, -1.)
    }
    let along = unit(cross(north, u));
    let angle = 85f64.to_radians();
    let (mut xyzs, mut lat, mut lon, mut coefficients, mut hemo, mut px, mut py) =
        (vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    let mut err = 0f64;
    let (mut dmin, mut dmax) = (1e9f64, -1e9f64);
    for sign in [1., -1.] {
        let radial = unit(add(mul(u, angle.cos()), mul(north, sign * angle.sin())));
        let increasing = unit(add(mul(u, -angle.sin()), mul(north, sign * angle.cos())));
        println!(
            "branch {} centre lat {:.4} lon {:.4}",
            sign,
            radial[2].asin().to_degrees(),
            radial[1].atan2(radial[0]).to_degrees()
        );
        for iy in 0..if large { 203 } else { 161 } {
            for ix in 0..if large { 203 } else { 81 } {
                let x = if large {
                    ix as f64 - 101.
                } else {
                    (ix as f64 - 40.) * 0.1
                };
                let y = if large {
                    iy as f64 - 101.
                } else {
                    (iy as f64 - 80.) * 0.05
                };
                let xyz = mul(
                    unit(add(
                        mul(radial, 1737.4),
                        add(mul(along, x), mul(increasing, y)),
                    )),
                    1737.4,
                );
                let delays: Vec<_> = ets
                    .iter()
                    .zip(&centres)
                    .map(|(e, c)| s.surface(*e, xyz).unwrap() - c)
                    .collect();
                let mut cf = fit(&delays);
                if large {
                    for v in &mut cf {
                        *v = (*v / 1e-13).round() * 1e-13;
                    }
                }
                for q in [-0.93, -0.41, 0.17, 0.76] {
                    let t = mid + 1800. * q;
                    let e = s.et(t)?;
                    let truth = s.surface(e, xyz)?
                        - if let Some(ref c) = reference {
                            eval(c, q)
                        } else {
                            s.echo(e, 0)?
                        };
                    err = err.max((eval(&cf, q) - truth).abs() * 440e6 * 2. * std::f64::consts::PI);
                }
                let dm = eval(&cf, 0.);
                let fd = -440e6 * (eval(&cf, 0.5 / 1800.) - eval(&cf, -0.5 / 1800.));
                dmin = dmin.min(fd);
                dmax = dmax.max(fd);
                xyzs.extend(xyz);
                lat.push((xyz[2] / 1737.4).asin().to_degrees());
                lon.push(xyz[1].atan2(xyz[0]).to_degrees());
                coefficients.extend(cf);
                hemo.push(sign);
                px.push(x);
                py.push(y);
                let _ = dm;
            }
        }
    }
    ensure!(err < 0.15, "phase interpolation holdout {err} rad");
    let h = hdf5::File::create(dir.join("geometry.h5"))?;
    for (k, v) in [
        ("centre_delay_coefficients", centre),
        ("point_delay_coefficients", coefficients),
        ("surface_xyz_km", xyzs),
        ("latitude_deg", lat),
        ("longitude_east_deg", lon),
        ("hemisphere", hemo),
        ("patch_x_km", px),
        ("patch_y_km", py),
        ("utc_extent_s", vec![start, start + 3600.]),
        ("validation", vec![err, dmin, dmax]),
    ] {
        if large && v.len() > 100 {
            h.new_dataset_builder()
                .with_data(&v)
                .shuffle()
                .deflate(4)
                .create(k)?;
        } else {
            save_vec(&h, k, &v)?;
        }
    }
    let differences: Vec<_> = basetimes
        .iter()
        .zip(baseline)
        .map(|(t, b)| (s.echo(s.et(*t).unwrap(), 0).unwrap() - b) * LIGHT / 2. * 1000.)
        .collect();
    save_vec(&h, "de442_minus_de440_centre_range_m", &differences)?;
    use sha2::{Digest, Sha256};
    let mut manifest = std::collections::BTreeMap::new();
    for name in [
        "naif0012.tls",
        "pck00011.tpc",
        "de442s.bsp",
        "earth_focus_20261128.bpc",
        "moon_pa_de440_200625.bpc",
        "moon_de440_250416.tf",
    ] {
        let bytes = std::fs::read(p.join("kernels").join(name))?;
        manifest.insert(
            name,
            serde_json::json!({"bytes":bytes.len(),"sha256":format!("{:x}",Sha256::digest(bytes))}),
        );
    }
    text(&h, "kernel_manifest", &serde_json::to_string(&manifest)?)?;
    save_vec(
        &h,
        "station_lat_lon_ellipsoid_height_km",
        &[18.3492, 109.6222, 0.060],
    )?;
    text(&h,"model","DE442s positions; DE440 lunar PA/ME orientation; WGS84 Sanya; 1737.4 km sphere, zero terrain elevation; no DEM; two-way light time; patch centre at 85 deg incidence, zero-Doppler meridian at midpoint")?;
    text(&h, "implementation", include_str!("focus-geometry.rs"))?;
    save_vec(
        &h,
        "patch_shape",
        &if large {
            vec![2., 203., 203.]
        } else {
            vec![2., 161., 81.]
        },
    )?;
    save_vec(
        &h,
        "selection_utc_extent_s",
        &if large {
            vec![mid - 600., mid + 600.]
        } else {
            vec![start, start + 3600.]
        },
    )?;
    if large {
        text(&h,"coefficient_quantization","Delay coefficients rounded to 1e-13 s for compact loss-controlled storage; conservative accumulated phase error <=0.0018 rad at 440 MHz; holdout includes quantization")?;
    }
    println!(
        "phase holdout {err} rad; midpoint relative Doppler {dmin}..{dmax} Hz; large-patch mode {large}"
    );
    Ok(())
}
