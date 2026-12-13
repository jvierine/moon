//! Local cross-section transfer from measured FAST echo and separate off-echo controls.
//! A single factor per channel is fitted to spatially interleaved training blocks.
use anyhow::{ensure, Result};
use lunar_sar::{pds70::Map, read_vec, save_vec, text};
use std::{collections::BTreeMap, path::Path};
#[allow(dead_code)]
#[path = "patch_support/frame.rs"]
mod frame;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;

fn median(v: &mut [f64]) -> f64 {
    let k = v.len() / 2;
    *v.select_nth_unstable_by(k, f64::total_cmp).1
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a.len()==10 || a.len()==12,"fast-patch-calibration OC SC OFF_OC OFF_SC STATES REF_POL_IMG REF_DEP_IMG REF_INC_IMG NEW_OUT [RADAR_OFFSET_E_KM RADAR_OFFSET_N_KM]");
    let shift = if a.len() == 12 {
        [a[10].parse::<f64>()?, a[11].parse::<f64>()?]
    } else {
        [0.; 2]
    };
    ensure!(shift.iter().all(|v| v.is_finite()));
    let files = a[1..5]
        .iter()
        .map(hdf5::File::open)
        .collect::<hdf5::Result<Vec<_>>>()?;
    let axis = read_vec(&files[0], "east_km")?;
    let centre = read_vec(&files[0], "centre_lon_lat_deg")?;
    let times = read_vec(&files[0], "utc_look_start_end_s")?;
    ensure!(times.len() == 2 && centre.len() == 2 && axis.len() > 1);
    let n = axis.len();
    for f in &files {
        ensure!(
            f.dataset("normalized_look_power")?.shape() == [1, n, n]
                && read_vec(f, "east_km")? == axis
                && read_vec(f, "north_km")? == axis
                && read_vec(f, "centre_lon_lat_deg")? == centre
                && read_vec(f, "utc_look_start_end_s")? == times,
            "different focus geometry"
        );
    }
    let data = files
        .iter()
        .map(|f| read_vec(f, "normalized_look_power"))
        .collect::<Result<Vec<_>>>()?;
    let st = hdf5::File::open(&a[5])?;
    let k =
        (((times[0] + times[1]) * 0.5 - read_vec(&st, "epoch_utc_s")?[0]) / 600.).floor() as usize;
    let states = read_vec(&st, "mid_frames")?;
    ensure!(
        (k + 1) * 36 <= states.len(),
        "dwell centre outside state coverage"
    );
    let v = frame::Frame {
        data: states[36 * k..36 * (k + 1)].try_into()?,
    }
    .view();
    let law = read_vec(&files[0], "scattering_law_parameters")?;
    let ref45 = scatter::law(45., &law);
    let rs = [Map::open(&a[6])?, Map::open(&a[7])?];
    let inc = Map::open(&a[8])?;
    let min_angle =
        if a[6].ends_with("fara_pol_level2.img") || a[6].ends_with("canon_pol_level2.img") {
            45.
        } else {
            25.
        };
    let max_angle = if inc.polar { 87. } else { 70. };
    let (sl, cl) = centre[0].to_radians().sin_cos();
    let (sb, cb) = centre[1].to_radians().sin_cos();
    let radius = 1737.4;
    let step = axis[1] - axis[0];
    let mut power = [vec![f64::NAN; n * n], vec![f64::NAN; n * n]];
    let mut noise = [vec![f64::NAN; n * n], vec![f64::NAN; n * n]];
    let mut blocks = BTreeMap::<(i32, i32), [f64; 5]>::new();
    for (j, &y) in axis.iter().enumerate() {
        for (i, &x) in axis.iter().enumerate() {
            // Output LAEA cell centre. Sample the source azimuthal-equidistant surface grid at the same body coordinate.
            let r = x.hypot(y);
            let theta = 2. * (r / (2. * radius)).asin();
            let b = if r > 0. { theta.sin() / r } else { 1. / radius };
            let p = [
                theta.cos() * cb * cl + b * (-x * sl - y * sb * cl),
                theta.cos() * cb * sl + b * (x * cl - y * sb * sl),
                theta.cos() * sb + b * y * cb,
            ];
            let fac = if r > 0. { radius * theta / r } else { 1. };
            let (u, w) = (
                (x * fac + shift[0] - axis[0]) / step,
                (y * fac + shift[1] - axis[0]) / step,
            );
            if u < 0. || w < 0. || u >= n as f64 - 1. || w >= n as f64 - 1. {
                continue;
            }
            let (ix, jy) = (u.floor() as usize, w.floor() as usize);
            let (dx, dy) = (u.fract(), w.fract());
            let at = |a: &[f64]| {
                (1. - dy) * ((1. - dx) * a[jy * n + ix] + dx * a[jy * n + ix + 1])
                    + dy * ((1. - dx) * a[(jy + 1) * n + ix] + dx * a[(jy + 1) * n + ix + 1])
            };
            let d: [f64; 3] = std::array::from_fn(|i| v[i] - radius * p[i]);
            let norm = d.iter().map(|s| s * s).sum::<f64>().sqrt();
            let mu = d.iter().zip(p).map(|(a, b)| a * b).sum::<f64>() / norm;
            if mu <= 0. {
                continue;
            }
            let angle = mu.clamp(-1., 1.).acos().to_degrees();
            let restore = scatter::law(angle, &law) / ref45;
            let idx = j * n + i;
            for ch in 0..2 {
                power[ch][idx] = at(&data[ch]) * restore;
                noise[ch][idx] = at(&data[ch + 2]) * restore;
            }
            let lon = p[1].atan2(p[0]).to_degrees();
            let lat = p[2].asin().to_degrees();
            let Some(angle_ref) =
                inc.sample(lon, lat)
                    .map(|a| if inc.degrees { a } else { a.to_degrees() })
            else {
                continue;
            };
            if (angle - angle_ref).abs() > 3. || !(min_angle..max_angle).contains(&angle_ref) {
                continue;
            }
            let (Some(oc), Some(sc)) = (rs[0].sample(lon, lat), rs[1].sample(lon, lat)) else {
                continue;
            };
            let block = blocks
                .entry(((x / 10.).floor() as i32, (y / 10.).floor() as i32))
                .or_default();
            let a = angle_ref;
            let obs = [power[0][idx], power[1][idx]];
            if obs.iter().all(|v| v.is_finite()) {
                block[0] += 1.;
                block[1] += obs[0];
                block[2] += obs[1];
                block[3] +=
                    oc * 10f64.powf((-1.4372 * a + 0.02545 * a * a - 0.000168 * a * a * a) / 10.);
                block[4] += sc * a.to_radians().cos();
            }
        }
    }
    // Estimate the thermal level from a disjoint gate after undoing the angular law.
    let mut floors = [0.; 2];
    for (ch, channel) in noise.iter().enumerate() {
        let (sum, count) = channel
            .iter()
            .filter(|v| v.is_finite())
            .fold((0., 0usize), |(sum, count), v| (sum + v, count + 1));
        ensure!(count > 0);
        floors[ch] = sum / count as f64;
    }
    let mut solution = [0.; 2];
    let mut raw = Vec::new();
    for (&(x, y), z) in &blocks {
        let oc = z[1] - floors[0] * z[0];
        let sc = z[2] - floors[1] * z[0];
        if z[0] * step * step >= 80. && oc > 0. && sc > 0. {
            raw.push([
                x as f64,
                y as f64,
                ((x + y).rem_euclid(2)) as f64,
                10. * (z[3] / oc).log10(),
                10. * (z[4] / sc).log10(),
            ]);
        }
    }
    let mut validation = Vec::new();
    for (ch, pol) in ["OC", "SC"].into_iter().enumerate() {
        let mut train: Vec<_> = raw
            .iter()
            .filter(|r| r[2] == 0.)
            .map(|r| r[3 + ch])
            .collect();
        let mut test: Vec<_> = raw
            .iter()
            .filter(|r| r[2] == 1.)
            .map(|r| r[3 + ch])
            .collect();
        ensure!(
            train.len() >= 8 && test.len() >= 8,
            "insufficient incidence-matched reference overlap ({}/{})",
            train.len(),
            test.len()
        );
        let db = median(&mut train);
        solution[ch] = 10f64.powf(db / 10.);
        test.iter_mut().for_each(|v| *v = db - *v);
        test.sort_by(f64::total_cmp);
        let stats = [
            db,
            test[test.len() / 10],
            test[test.len() / 2],
            test[9 * test.len() / 10],
        ];
        println!("{pol} {} training and {} held-out 10 km blocks; scale {:.2} dB, held-out P10/50/90 {:+.2}/{:+.2}/{:+.2} dB",train.len(),test.len(),db,stats[1],stats[2],stats[3]);
        validation.extend(stats);
    }
    let dest = Path::new(&a[9]);
    let out = hdf5::File::create_excl(dest)?;
    save_vec(&out, "centre_lon_lat_deg", &centre)?;
    save_vec(&out, "pixel_km", &[step])?;
    save_vec(&out, "x0_km", &[axis[0] - step / 2.])?;
    save_vec(&out, "y0_km", &[axis[0] - step / 2.])?;
    save_vec(&out, "utc_look_start_end_s", &times)?;
    save_vec(&out, "common_radar_offset_east_north_km", &shift)?;
    text(
        &out,
        "reference_product",
        Path::new(&a[6])
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("Arecibo-GBT 70 cm"),
    )?;
    out.new_dataset::<f64>()
        .shape((2, 4))
        .create("scale_and_validation_db")?
        .write_raw(&validation)?;
    out.new_dataset::<f64>()
        .shape((raw.len(), 5))
        .create("spatial_validation")?
        .write_raw(&raw.concat())?;
    for (ch, pol) in ["oc", "sc"].iter().enumerate() {
        let noise_mean = floors[ch];
        save_vec(&out, &format!("{pol}_offecho_mean"), &[noise_mean])?;
        let sigma: Vec<f32> = power[ch]
            .iter()
            .map(|p| ((p - noise_mean) * solution[ch]) as f32)
            .collect();
        out.new_dataset::<f32>()
            .shape((n, n))
            .create(format!("{pol}_sigma0").as_str())?
            .write_raw(&sigma)?;
    }
    text(&out,"quantity","Signed 430 MHz bistatic backscatter cross section per unit lunar surface area (m2/m2). Cell integrated cross section is sigma0 times the equal-area cell area in m2.")?;
    text(&out,"calibration","One independently fitted multiplicative factor per polarization for this footprint. Matched off-echo control processed with the same aperture. Reference: Arecibo-GBT 70 cm archive; absolute scale uncertainty up to 3 dB. Spatial validation columns: east block, north block, holdout flag, OC and SC reference/FAST power in dB.")?;
    Ok(())
}
