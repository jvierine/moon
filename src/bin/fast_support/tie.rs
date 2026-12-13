//! Tie the large-scale mosaic to locally calibrated footprints on measured overlap.
//! Keep half the 20 km blocks out of each fit and record their transfer errors.
use super::surface::*;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::{collections::BTreeMap, path::Path};
pub(super) fn apply(dir: &Path) -> Result<()> {
    let wide = Raster::open(&dir.join("wide.h5"), ["oc_sigma0", "sc_sigma0"])?;
    let mut weights = vec![0f32; wide.p[0].len()];
    let mut correction = [vec![0f32; weights.len()], vec![0f32; weights.len()]];
    let mut records = Vec::<[f64; 9]>::new();
    let mut files = std::fs::read_dir(dir)?.collect::<std::io::Result<Vec<_>>>()?;
    files.sort_by_key(|p| p.file_name());
    for entry in files {
        let path = entry.path();
        if path.file_name().unwrap() == "wide.h5" {
            continue;
        }
        let h = hdf5::File::open(&path)?;
        let ll = read_vec(&h, "centre_lon_lat_deg")?;
        let ctr = direction(ll[0], ll[1]);
        let east = direction(ll[0] + 90., 0.);
        let north = direction(ll[0] + 180., 90. - ll[1]);
        let m = Raster::open(&path, ["oc_sigma0", "sc_sigma0"])?;
        let mut blocks = BTreeMap::<(i32, i32), [f64; 5]>::new();
        for k in 0..m.p[0].len() {
            let (x, y) = m.coords(k);
            let rr = (x * x + y * y) / R.powi(2);
            let g = (1. - rr / 4.).sqrt() / R;
            let p =
                std::array::from_fn(|i| (1. - rr / 2.) * ctr[i] + g * (x * east[i] + y * north[i]));
            let (u, v) = xy(p);
            let Some(j) = wide.at(u, v) else { continue };
            if !(0..2).all(|ch| m.p[ch][k].is_finite() && wide.p[ch][j].is_finite()) {
                continue;
            }
            let b = blocks
                .entry(((x / 10.).floor() as i32, (y / 10.).floor() as i32))
                .or_default();
            b[0] += 1.;
            for ch in 0..2 {
                b[1 + ch] += m.p[ch][k] as f64;
                b[3 + ch] += wide.p[ch][j] as f64
            }
        }
        let mut obs = Vec::new();
        for ((i, j), b) in blocks {
            if b[0] * m.dx * m.dx >= 80. && b[1..].iter().all(|v| *v > 0.) {
                obs.push((i, j, [0, 1].map(|ch| 10. * (b[1 + ch] / b[3 + ch]).log10())));
            }
        }
        let training = |i: i32, j: i32| (i.div_euclid(2) + j.div_euclid(2)).rem_euclid(2) == 0;
        let mut correction_db = [0.; 2];
        for ch in 0..2 {
            let mut t: Vec<_> = obs
                .iter()
                .filter(|(i, j, _)| training(*i, *j))
                .map(|(_, _, v)| v[ch])
                .collect();
            ensure!(t.len() > 10);
            correction_db[ch] = median(&mut t);
        }
        for (i, j, r) in obs {
            records.push([
                ll[0],
                ll[1],
                i as f64,
                j as f64,
                u8::from(training(i, j)) as f64,
                r[0],
                r[1],
                correction_db[0],
                correction_db[1],
            ]);
        }
        let (u, v) = xy(ctr);
        let x0 = ((u - wide.x - 350.).floor().max(0.)) as usize;
        let y0 = ((v - wide.y - 350.).floor().max(0.)) as usize;
        let width = wide.w;
        let height = wide.p[0].len() / width;
        for j in y0..(y0 + 701).min(height) {
            for i in x0..(x0 + 701).min(width) {
                let k = j * width + i;
                let (x, y) = wide.coords(k);
                let p = pos(x, y);
                let d = dot(p, ctr);
                if d <= 0.98 {
                    continue;
                }
                let a = (2. / (1. + d)).sqrt() * R;
                let beyond = (a * dot(east, p)).abs().max((a * dot(north, p)).abs()) - 50.;
                let t = (1. - beyond.max(0.) / 95.).clamp(0., 1.);
                let w = (t * t * (3. - 2. * t)) as f32;
                weights[k] += w;
                for ch in 0..2 {
                    correction[ch][k] += w * correction_db[ch] as f32
                }
            }
        }
    }
    let out = hdf5::File::open_rw(dir.join("wide.h5"))?;
    for (ch, name) in ["oc_sigma0", "sc_sigma0"].iter().enumerate() {
        let mut values = wide.p[ch].clone();
        for (k, v) in values.iter_mut().enumerate() {
            if weights[k] > 0. {
                *v *= 10f32.powf(correction[ch][k] / weights[k].max(1.) / 10.);
            }
        }
        out.dataset(name)?.write_raw(&values)?
    }
    out.new_dataset::<f64>()
        .shape((records.len(), 9))
        .create("local_transfer_lon_lat_block_xy_train_measured_oc_sc_applied_oc_sc_db")?
        .write_raw(&records.concat())?;
    Ok(())
}
