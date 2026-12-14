//! External check on unused Arecibo–GBT quadrangles, in observed-incidence sigma0.
use anyhow::{ensure, Result};
use lunar_sar::{pds70::Map, text};
use std::{collections::BTreeMap, path::Path};
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() >= 6,
        "fast-independent-reference WIDE_H5 DATA_ROOT ARCHIVE OUTPUT QUADRANGLE..."
    );
    let m = Raster::open(Path::new(&a[1]), ["oc_sigma0", "sc_sigma0"])?;
    let st = hdf5::File::open(Path::new(&a[2]).join("root-20221018/sector-states.h5"))?;
    let v = views(&st)?;
    let mean: V =
        std::array::from_fn(|i| v.iter().map(|s| s.1.rx[i]).sum::<f64>() / v.len() as f64);
    let file = hdf5::File::create_excl(&a[4])?;
    for id in &a[5..] {
        let load = |pol: &str| Map::open(&format!("{}/{}_{}_level2.img", a[3], id, pol));
        let oc = load("pol")?;
        let sc = load("dep")?;
        let ang = load("inc")?;
        let mut offsets = Vec::new();
        let mut bins = BTreeMap::<(usize, usize), [f64; 8]>::new();
        for j in (0..m.p[0].len() / m.w).step_by(4) {
            for i in (0..m.w).step_by(4) {
                let k = j * m.w + i;
                if !m.p.iter().all(|p| p[k].is_finite()) {
                    continue;
                }
                let (x, y) = m.coords(k);
                let p = pos(x, y);
                let lon = p[1].atan2(p[0]).to_degrees().rem_euclid(360.);
                let lat = p[2].asin().to_degrees();
                let Some(ai) = ang.sample(lon, lat) else {
                    continue;
                };
                let inc = if ang.degrees { ai } else { ai.to_degrees() };
                let r = minus(mean, p.map(|x| R * x));
                let obs = (dot(r, p) / dot(r, r).sqrt())
                    .clamp(-1., 1.)
                    .acos()
                    .to_degrees();
                if (25.0..=85.0).contains(&inc) {
                    offsets.push(obs - inc);
                }
                if !(25.0..=85.0).contains(&inc)
                    || !(25.0..=85.0).contains(&obs)
                    || (inc - obs).abs() > 12.
                {
                    continue;
                }
                let (Some(o), Some(s)) = (oc.sample(lon, lat), sc.sample(lon, lat)) else {
                    continue;
                };
                let b = bins.entry((i / 32, j / 32)).or_default();
                b[0] += 1.;
                b[1] += inc;
                b[2] += obs;
                b[3] += f64::from(m.p[0][k]);
                b[4] += f64::from(m.p[1][k]);
                b[5] += o * 10f64
                    .powf((-1.4372 * obs + 0.02545 * obs.powi(2) - 0.000168 * obs.powi(3)) / 10.);
                b[6] += s * obs.to_radians().cos();
                b[7] += lat;
            }
        }
        offsets.sort_unstable_by(f64::total_cmp);
        if !offsets.is_empty() {
            println!(
                "{id} FAST minus archive incidence median {:.2} deg",
                offsets[offsets.len() / 2]
            );
        }
        let mut rows = vec![];
        let mut by_band: [[Vec<f64>; 2]; 3] = Default::default();
        for ((i, j), b) in bins {
            if b[0] < 50. || b[3..7].iter().any(|x| *x <= 0.) {
                continue;
            }
            let lat = b[7] / b[0];
            let diff = [10. * (b[3] / b[5]).log10(), 10. * (b[4] / b[6]).log10()];
            let z = if lat.abs() < 10. { 1 } else { 2 };
            for ch in 0..2 {
                by_band[0][ch].push(diff[ch]);
                by_band[z][ch].push(diff[ch]);
            }
            rows.extend([
                i as f64 * 32. + 16. + m.x,
                j as f64 * 32. + 16. + m.y,
                b[0],
                b[1] / b[0],
                b[2] / b[0],
                diff[0],
                diff[1],
                lat,
            ]);
        }
        ensure!(!rows.is_empty(), "no paired tiles for {id}");
        file.new_dataset::<f64>()
            .shape((rows.len() / 8, 8))
            .create(id.as_str())?
            .write_raw(&rows)?;
        for (z, v) in by_band.iter_mut().enumerate() {
            for (ch, ls) in v.iter_mut().enumerate() {
                if ls.len() < 5 {
                    continue;
                }
                ls.sort_unstable_by(f64::total_cmp);
                println!(
                    "{id} {} {} n={} P10/median/P90 {:+.2}/{:+.2}/{:+.2} dB",
                    ["all", "within 10 deg latitude", "outside 10 deg latitude"][z],
                    ["OC", "SC"][ch],
                    ls.len(),
                    ls[ls.len() / 10],
                    ls[ls.len() / 2],
                    ls[ls.len() * 9 / 10]
                );
            }
        }
    }
    text(&file,"columns","x and y km in wide Lambert grid, sample count, reference incidence degrees, FAST spherical incidence degrees, OC/SC separate FAST minus archive in dB, latitude degrees. Archive empirical angular response evaluated at FAST spherical incidence. Both reference and FAST incidence restricted to 25–85 degrees, with difference up to 12 degrees. No fitted calibration offset applied. Terrain-dependent angular differences can remain.")?;
    Ok(())
}
