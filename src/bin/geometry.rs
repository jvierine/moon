// Quick-look geometry uses the same native CSPICE implementation as focused imaging.
use anyhow::{ensure, Result};
use lunar_sar::{spice::*, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let lib = a
        .get(2)
        .map(String::as_str)
        .unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib");
    let s = Spice::new(lib, &p.join("kernels"), "de440s.bsp")?;
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let start = inv
        .iter()
        .map(|e| e.first.utc)
        .fold(f64::INFINITY, f64::min);
    let end = inv
        .iter()
        .map(|e| e.last.utc)
        .fold(f64::NEG_INFINITY, f64::max);
    let n = ((end - start) / 5.).ceil() as usize + 1;
    let (mut ts, mut near, mut center, mut limb, mut fd, mut ipps, mut fronts, mut ends) = (
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
    );
    for i in 0..n {
        let t = start + (end - start) * i as f64 / (n - 1) as f64;
        let et = s.et(t)?;
        let a = s.echo(et, 1)?;
        let b = s.echo(et, 2)?;
        let cc = s.echo(et, 0)?;
        ensure!(a < b && b < cc && cc < 3., "lunar delays invariant");
        let row = inv
            .iter()
            .min_by(|x, y| {
                let d = |e: &Entry| (e.first.utc - t).max(0.).max(t - e.last.utc);
                d(x).total_cmp(&d(y))
            })
            .unwrap();
        ts.push(t);
        near.push(a);
        center.push(cc);
        limb.push(b);
        fd.push(-440e6 * (s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?));
        ipps.push(row.first.ipp_us * 1e-6);
        fronts.push(row.first.front_us * 1e-6);
        ends.push(row.first.front_us * 1e-6 + row.first.ns as f64 / row.first.fs);
    }
    let f = hdf5::File::create(p.join("geometry-rust.h5"))?;
    for (k, v) in [
        ("utc_s", ts),
        ("near_delay_s", near),
        ("center_delay_s", center),
        ("limb_delay_s", limb),
        ("doppler_hz", fd),
        ("ipp_s", ipps),
        ("gate_start_s", fronts),
        ("gate_end_s", ends),
    ] {
        save_vec(&f, k, &v)?;
    }
    text(&f, "implementation", include_str!("geometry.rs"))?;
    text(&f,"station","WGS84 18.3492 N, 109.6222 E, assumed ellipsoid height 60 m; GPX loop confirms horizontal position")?;
    text(&f,"model","DE440s; DE440 lunar binary PCK and MOON_ME frame; high-precision ITRF93 Earth PCK; 1737.4 km sphere, no DEM; independent uplink/downlink light time")?;
    text(
        &f,
        "frequency_sign",
        "positive Doppler approaching; -440MHz*d(two-way delay)/dt",
    )?;
    println!(
        "Rust CSPICE geometry: {} to {}; {n} samples",
        stamp(start),
        stamp(end)
    );
    if !p.join("profiles-rust/064.h5").exists() {
        return Ok(());
    }
    let ph = hdf5::File::open(p.join("profiles-rust/064.h5"))?;
    let pt = read_vec(&ph, "utc_s")?;
    let mid = pt.iter().sum::<f64>() / pt.len() as f64;
    let et = s.et(mid)?;
    let moon = s.position("MOON", et - 1.2)?;
    let view = s.rotate("J2000", "MOON_ME", et - 1.2, sub(s.site(et)?, moon))?;
    let near = s.echo(et, 1)?;
    let rate = s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?;
    let mut la = vec![];
    let mut lo = vec![];
    let mut rr = vec![];
    let mut dd = vec![];
    for lat in (-88..=88).step_by(2) {
        for lon in (-180..=180).step_by(2) {
            let a = (lat as f64).to_radians();
            let b = (lon as f64).to_radians();
            let xyz = mul([a.cos() * b.cos(), a.cos() * b.sin(), a.sin()], 1737.4);
            la.push(lat as f64);
            lo.push(lon as f64);
            if xyz
                .iter()
                .zip(sub(view, xyz))
                .map(|(a, b)| a * b)
                .sum::<f64>()
                <= 0.
            {
                rr.push(f64::NAN);
                dd.push(f64::NAN);
                continue;
            }
            rr.push((s.surface(et, xyz)? - near) * LIGHT / 2.);
            dd.push(-440e6 * (s.surface(et + 0.5, xyz)? - s.surface(et - 0.5, xyz)? - rate));
        }
    }
    let h = hdf5::File::create(p.join("lunar-mapping-rust.h5"))?;
    for (k, v) in [
        ("latitude_deg", la),
        ("longitude_east_deg", lo),
        ("range_km", rr),
        ("doppler_hz", dd),
    ] {
        h.new_dataset::<f64>()
            .shape((89, 181))
            .create(k)?
            .write_raw(&v)?;
    }
    text(&h,"frame","MOON_ME; east-positive longitude; DE440 lunar orientation; spherical 1737.4 km radius; no DEM")?;
    text(
        &h,
        "doppler",
        "relative to Moon-centre bulk Doppler at 440 MHz; positive approaching",
    )?;
    save_vec(&h, "utc_s", &[mid])?;
    text(&h, "implementation", include_str!("geometry.rs"))?;
    Ok(())
}
