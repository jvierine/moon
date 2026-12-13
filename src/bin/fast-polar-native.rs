//! Transfer observed-incidence backscatter to the full October 20 polar aperture at native sampling.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use std::path::Path;
#[path = "fast_support/noise.rs"]
mod noise;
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
        "fast-polar-native NATIVE_H5 CALIBRATED_WIDE DATA_ROOT OFF_ECHO_OC_SC_DIR OUTPUT_H5"
    );
    let f = hdf5::File::open(&a[1])?;
    let wide = Raster::open(Path::new(&a[2]), ["oc_sigma0", "sc_sigma0"])?;
    let ll = read_vec(&f, "centre_lon_lat_deg")?;
    let dx = read_vec(&f, "pixel_km")?[0];
    let n = f.dataset("oc_power")?.shape()[0];
    ensure!(dx == 0.25 && f.dataset("sc_power")?.shape() == [n, n]);
    let (x0, y0) = if f.link_exists("crop_centre_km") {
        let c = read_vec(&f, "crop_centre_km")?;
        (c[0] - (n as f64) * dx / 2., c[1] - (n as f64) * dx / 2.)
    } else {
        (-(n as f64) * dx / 2., -(n as f64) * dx / 2.)
    };
    let centre = direction(ll[0], ll[1]);
    let east = direction(ll[0] + 90., 0.);
    let north = direction(ll[0] + 180., 90. - ll[1]);
    let surface = |i: usize, j: usize| {
        let (x, y) = (x0 + (i as f64 + 0.5) * dx, y0 + (j as f64 + 0.5) * dx);
        let rr = (x * x + y * y) / (R * R);
        let k = (1. - rr / 4.).sqrt() / R;
        std::array::from_fn(|z| (1. - rr / 2.) * centre[z] + k * (x * east[z] + y * north[z]))
    };
    let b = Path::new(&a[3]);
    let geo = hdf5::File::open(b.join("root-20221020/sector-states.h5"))?;
    let mut views = views(&geo)?;
    views.retain(|r| r.0 <= 6400.);
    let floor = noise::Floor::new(
        Path::new(&a[4]),
        &views,
        0.,
        6400.,
        read_vec(&geo, "carrier_hz")?[0],
    )?;
    let rx: V = std::array::from_fn(|k| {
        views.iter().map(|(_, v)| v.rx[k]).sum::<f64>() / views.len() as f64
    });
    let mut law = read_vec(
        &hdf5::File::open(b.join("root-20221020/scattering-law.h5"))?,
        "parameters",
    )?;
    scatter::complete_end_bins(&mut law)?;
    let reference = scatter::law(45., &law);
    let wh = hdf5::File::open(&a[2])?;
    let mask = wh.dataset("contributing_dwells")?.read_raw::<u16>()?;
    let thermal = wh.link_exists("thermal_floor_subtracted")
        && read_vec(&wh, "thermal_floor_subtracted")?[0] > 0.;
    let out = hdf5::File::create_excl(&a[5])?;
    for (key, v) in [
        ("centre_lon_lat_deg", ll),
        ("pixel_km", vec![dx]),
        ("x0_km", vec![x0]),
        ("y0_km", vec![y0]),
        (
            "utc_look_start_end_s",
            vec![
                read_vec(&geo, "epoch_utc_s")?[0],
                read_vec(&geo, "epoch_utc_s")?[0] + 6400.,
            ],
        ),
    ] {
        save_vec(&out, key, &v)?;
    }
    // Accumulate matched 12 km means in linear power. Leave out alternating blocks in both axes.
    const B: usize = 48;
    let nb = n.div_ceil(B);
    let mut matched = Vec::new();
    for (ch, pol) in ["oc", "sc"].iter().enumerate() {
        let mut raw = f.dataset(&format!("{pol}_power"))?.read_raw::<f32>()?;
        let mut blocks = vec![[0.; 3]; nb * nb];
        for j in 0..n {
            for i in 0..n {
                let k = j * n + i;
                if !raw[k].is_finite() {
                    continue;
                }
                let p = surface(i, j);
                let (u, v) = xy(p);
                let Some(w) = wide.at(u, v) else {
                    raw[k] = f32::NAN;
                    continue;
                };
                if mask[w] & (1 << 12) == 0 || !wide.p[ch][w].is_finite() {
                    raw[k] = f32::NAN;
                    continue;
                }
                let measured = raw[k] as f64 * restore(p, rx, &law, reference)
                    - if thermal {
                        floor.level[ch] * floor.density(p)
                    } else {
                        0.
                    };
                raw[k] = measured as f32;
                let block = &mut blocks[(j / B) * nb + i / B];
                block[0] += 1.;
                block[1] += measured;
                block[2] += wide.p[ch][w] as f64;
            }
        }
        let mut corrections = vec![f64::NAN; nb * nb];
        let mut hold = Vec::new();
        for y in 0..nb {
            for x in 0..nb {
                let k = y * nb + x;
                if blocks[k][0] == 0. {
                    continue;
                }
                let mut local = Vec::new();
                for jj in y.saturating_sub(4)..=(y + 4).min(nb - 1) {
                    for ii in x.saturating_sub(4)..=(x + 4).min(nb - 1) {
                        let z = blocks[jj * nb + ii];
                        if (ii + jj) % 2 != 0 || z[0] < 96. || z[1] <= 0. || z[2] <= 0. {
                            continue;
                        }
                        let d2 =
                            ((ii as f64 - x as f64).powi(2) + (jj as f64 - y as f64).powi(2)) / 4.;
                        local.push((10. * (z[2] / z[1]).log10(), (-0.5 * d2).exp() * z[0]));
                    }
                }
                if local.len() < 2 {
                    continue;
                }
                local.sort_by(|a, b| a.0.total_cmp(&b.0));
                let total: f64 = local.iter().map(|v| v.1).sum();
                let mut sum = 0.;
                let mut mid = local[0].0;
                for (v, w) in &local {
                    sum += w;
                    if sum >= total / 2. {
                        mid = *v;
                        break;
                    }
                }
                let mut sw = 0.;
                let mut sm = 0.;
                for (v, w) in local {
                    let w = w * (1.5 / (v - mid).abs().max(1e-10)).min(1.);
                    sw += w;
                    sm += w * v;
                }
                let db = sm / sw;
                corrections[k] = db;
                let z = blocks[k];
                if (x + y) % 2 == 1 && z[0] >= 96. && z[1] > 0. && z[2] > 0. {
                    let r = 10. * (z[1] / z[2]).log10() + db;
                    hold.push(r.abs());
                    matched.extend([ch as f64, x as f64, y as f64, z[0], db, r]);
                }
            }
        }
        let mut count = 0;
        for j in 0..n {
            for i in 0..n {
                let k = j * n + i;
                if !raw[k].is_finite() {
                    continue;
                }
                let (u, v) = (
                    ((i as f64 + 0.5) / B as f64 - 0.5).clamp(0., nb as f64 - 1.),
                    ((j as f64 + 0.5) / B as f64 - 0.5).clamp(0., nb as f64 - 1.),
                );
                let mut sw = 0.;
                let mut sm = 0.;
                for (yy, wy) in [
                    (v.floor() as usize, 1. - v.fract()),
                    (v.ceil() as usize, v.fract()),
                ] {
                    for (xx, wx) in [
                        (u.floor() as usize, 1. - u.fract()),
                        (u.ceil() as usize, u.fract()),
                    ] {
                        let c = corrections[yy * nb + xx];
                        if c.is_finite() {
                            sw += wx * wy;
                            sm += wx * wy * c;
                        }
                    }
                }
                if sw > 0. {
                    raw[k] *= 10f64.powf(sm / sw / 10.) as f32;
                    count += 1;
                } else {
                    raw[k] = f32::NAN;
                }
            }
        }
        ensure!(!hold.is_empty());
        hold.sort_by(f64::total_cmp);
        println!("{pol}: {count} native pixels, {} independent matched blocks, median/P90 absolute relative offset {:.2}/{:.2} dB",hold.len(),hold[hold.len()/2],hold[hold.len()*9/10]);
        out.new_dataset::<f32>()
            .shape((n, n))
            .chunk((100.min(n), 100.min(n)))
            .deflate(2)
            .create(format!("{pol}_sigma0").as_str())?
            .write_raw(&raw)?;
    }
    out.new_dataset::<f64>()
        .shape((matched.len() / 6, 6))
        .create("holdout_channel_block_xy_count_gain_residual_db")?
        .write_raw(&matched)?;
    text(&out,"method","October 20 full-aperture dual-polarization backscatter. Smooth per-channel transfer on matched 12 km blocks against the observed-incidence wide mosaic where October 20 contributes. Alternate blocks reserved for validation. Pixel size is sampling.")?;
    Ok(())
}
