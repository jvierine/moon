//! Tie the local footprints to the large-scale mosaic on measured overlap.
//! Keep half the 20 km blocks out of each fit and record their transfer errors.
use super::surface::*;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::{collections::BTreeMap, path::Path};
pub(super) fn apply(dir: &Path) -> Result<()> {
    let wide = Raster::open(&dir.join("wide.h5"), ["oc_sigma0", "sc_sigma0"])?;
    let mut records = Vec::<[f64; 9]>::new();
    let mut files = std::fs::read_dir(dir)?.collect::<std::io::Result<Vec<_>>>()?;
    files.sort_by_key(|p| p.file_name());
    for entry in files {
        let path = entry.path();
        if path.file_name().unwrap() == "wide.h5" {
            continue;
        }
        let h = hdf5::File::open_rw(&path)?;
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
                -correction_db[0],
                -correction_db[1],
            ]);
        }
        // A patch boundary cannot change the estimated gain of the wide map.
        // Apply one scale per channel to this entire independent aperture.
        for (ch, key) in ["oc_sigma0", "sc_sigma0"].into_iter().enumerate() {
            let factor = 10f32.powf(-correction_db[ch] as f32 / 10.);
            let values: Vec<_> = m.p[ch].iter().map(|v| v * factor).collect();
            h.dataset(key)?.write_raw(&values)?;
        }
        lunar_sar::save_vec(&h, "patch_to_wide_oc_sc_db", &correction_db.map(|x| -x))?;
    }
    let out = hdf5::File::open_rw(dir.join("wide.h5"))?;
    out.new_dataset::<f64>()
        .shape((records.len(), 9))
        .create("local_transfer_lon_lat_block_xy_train_measured_oc_sc_applied_oc_sc_db")?
        .write_raw(&records.concat())?;
    Ok(())
}
