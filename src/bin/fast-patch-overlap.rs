//! Compare archive, focused patch and wide-field mosaic on identical 10 km areas.
use anyhow::{ensure, Result};
use lunar_sar::{pds70::Map, read_vec};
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
        a.len() == 6,
        "fast-patch-overlap WIDE_H5 PATCH_DIR PDS_DIR DATA_ROOT OUT_H5"
    );
    let wide = Raster::open(Path::new(&a[1]), ["oc_sigma0", "sc_sigma0"])?;
    let mut paths = std::fs::read_dir(&a[2])?.collect::<std::io::Result<Vec<_>>>()?;
    paths.sort_by_key(|p| p.file_name());
    let out = hdf5::File::create_excl(&a[5])?;
    for file in paths {
        let path = file.path();
        let id = path.file_stem().unwrap().to_str().unwrap();
        if id == "wide" {
            continue;
        }
        let h = hdf5::File::open(&path)?;
        let regional = if h.link_exists("regional_reference_offset_db") {
            10f64.powf(read_vec(&h, "regional_reference_offset_db")?[0] / 10.)
        } else {
            1.
        };
        let ll = read_vec(&h, "centre_lon_lat_deg")?;
        let ctr = direction(ll[0], ll[1]);
        let east = direction(ll[0] + 90., 0.);
        let north = direction(ll[0] + 180., 90. - ll[1]);
        let time = read_vec(&h, "utc_look_start_end_s")?;
        let t = (time[0] + time[1]) * 0.5;
        let day = if t < 1666150000. {
            "20221018"
        } else {
            "20221020"
        };
        let state =
            hdf5::File::open(Path::new(&a[4]).join(format!("root-{day}/sector-states.h5")))?;
        let elapsed = t - read_vec(&state, "epoch_utc_s")?[0];
        let frames = views(&state)?;
        let rx = frames
            .iter()
            .min_by(|x, y| (x.0 - elapsed).abs().total_cmp(&(y.0 - elapsed).abs()))
            .unwrap()
            .1
            .rx;
        let product = h
            .attr("reference_product")?
            .read_scalar::<hdf5::types::VarLenUnicode>()?;
        let quad = product.as_str().split('_').next().unwrap();
        let reference = |ch: &str| Map::open(&format!("{}/{}_{}_level2.img", a[3], quad, ch));
        let refs = [reference("pol")?, reference("dep")?];
        let angle = reference("inc")?;
        let m = Raster::open(&path, ["oc_sigma0", "sc_sigma0"])?;
        let mut blocks = BTreeMap::<(i32, i32), [f64; 7]>::new();
        for i in 0..m.p[0].len() {
            let (x, y) = m.coords(i);
            let rr = (x * x + y * y) / (R * R);
            let k = (1. - rr / 4.).sqrt() / R;
            let p =
                std::array::from_fn(|j| (1. - rr / 2.) * ctr[j] + k * (x * east[j] + y * north[j]));
            let (xx, yy) = xy(p);
            let Some(j) = wide.at(xx, yy) else { continue };
            if !(0..2).all(|ch| m.p[ch][i].is_finite() && wide.p[ch][j].is_finite()) {
                continue;
            }
            let lon = p[1].atan2(p[0]).to_degrees();
            let lat = p[2].asin().to_degrees();
            let Some(v) = angle.sample(lon, lat) else {
                continue;
            };
            let inc = if angle.degrees { v } else { v.to_degrees() };
            let dir = minus(rx, p.map(|v| v * R));
            let obs = (dot(dir, p) / dot(dir, dir).sqrt())
                .clamp(-1., 1.)
                .acos()
                .to_degrees();
            if (inc - obs).abs() > 3.
                || inc
                    < if ["fara", "canon"].contains(&quad) {
                        45.
                    } else {
                        25.
                    }
                || inc > if angle.polar { 87. } else { 70. }
            {
                continue;
            }
            let (Some(o), Some(s)) = (refs[0].sample(lon, lat), refs[1].sample(lon, lat)) else {
                continue;
            };
            let a = blocks
                .entry(((x / 10.).floor() as i32, (y / 10.).floor() as i32))
                .or_default();
            a[0] += 1.;
            let rf = [
                o * 10f64
                    .powf((-1.4372 * inc + 0.02545 * inc * inc - 0.000168 * inc.powi(3)) / 10.),
                s * inc.to_radians().cos(),
            ];
            for ch in 0..2 {
                a[1 + ch] += m.p[ch][i] as f64;
                a[3 + ch] += wide.p[ch][j] as f64;
                a[5 + ch] += rf[ch] * regional
            }
        }
        let log = |v: f64| 10. * v.log10();
        let mut rows = Vec::new();
        for ((x, y), b) in blocks {
            if b[0] * m.dx * m.dx < 80. || b[1..].iter().any(|v| *v <= 0.) {
                continue;
            }
            let mut row = vec![x as f64, y as f64, b[0]];
            for ch in 0..2 {
                row.extend([
                    log(b[1 + ch] / b[5 + ch]),
                    log(b[3 + ch] / b[5 + ch]),
                    log(b[1 + ch] / b[3 + ch]),
                ]);
            }
            rows.push(row)
        }
        ensure!(!rows.is_empty());
        print!("{id:28} {:6.1} {:6.1} {:3} tiles", ll[0], ll[1], rows.len());
        for j in 3..9 {
            print!(
                " {:+6.2}",
                median(&mut rows.iter().map(|r| r[j]).collect::<Vec<_>>())
            );
        }
        println!();
        out.new_dataset::<f64>()
            .shape((rows.len(), 9))
            .create(id)?
            .write_raw(&rows.concat())?;
    }
    Ok(())
}
