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
        (6..=8).contains(&a.len()),
        "fast-polar-native NATIVE_H5 CALIBRATED_WIDE DATA_ROOT OFF_ECHO_OC_SC_DIR OUTPUT_H5 [EARLY_MOSAIC TIES | FIRST_PASS_DWELL]"
    );
    let f = hdf5::File::open(&a[1])?;
    let wide = Raster::open(Path::new(&a[2]), ["oc_sigma0", "sc_sigma0"])?;
    let ll = read_vec(&f, "centre_lon_lat_deg")?;
    let dx = read_vec(&f, "pixel_km")?[0];
    let n = f.dataset("oc_power")?.shape()[0];
    let field = a.len() == 7;
    let (day, start, end, bit) = if field {
        let windows =
            std::fs::read_to_string(Path::new(&a[3]).join("centres/20221018-one/windows.txt"))?;
        let (i, line) = windows
            .lines()
            .enumerate()
            .find(|(_, l)| l.split_whitespace().next() == Some(a[6].as_str()))
            .ok_or_else(|| anyhow::anyhow!("unknown dwell"))?;
        let words: Vec<_> = line.split_whitespace().collect();
        ensure!(i < 6 && n == 1800);
        (
            "20221018",
            words[1].parse::<f64>()?,
            words[2].parse::<f64>()?,
            i,
        )
    } else {
        ("20221020", 0., 6400., 12)
    };
    ensure!(dx == (if field { 0.5 } else { 0.25 }) && f.dataset("sc_power")?.shape() == [n, n]);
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
    let geo = hdf5::File::open(b.join(format!("root-{day}/sector-states.h5")))?;
    let mut views = views(&geo)?;
    views.retain(|r| r.0 >= start && r.0 <= end);
    let floor = noise::Floor::new(
        Path::new(&a[4]),
        &views,
        start,
        end,
        read_vec(&geo, "carrier_hz")?[0],
    )?;
    let rx: V = std::array::from_fn(|k| {
        views.iter().map(|(_, v)| v.rx[k]).sum::<f64>() / views.len() as f64
    });
    let mut law = read_vec(
        &hdf5::File::open(b.join(format!("root-{day}/scattering-law.h5")))?,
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
                read_vec(&geo, "epoch_utc_s")?[0] + start,
                read_vec(&geo, "epoch_utc_s")?[0] + end,
            ],
        ),
    ] {
        save_vec(&out, key, &v)?;
    }
    // Register both polarizations with one robust integer translation. This keeps
    // one native sample per cell and avoids interpolating focused speckle.
    let early = if a.len() == 8 {
        let src = hdf5::File::open(&a[6])?;
        ensure!(
            read_vec(&src, "centre_lon_lat_deg")? == read_vec(&f, "centre_lon_lat_deg")?
                && read_vec(&src, "pixel_km")? == [dx]
                && n == 6560
        );
        let ties = hdf5::File::open(&a[7])?;
        let mut offsets = vec![];
        for key in ["oc_power", "sc_power"] {
            ensure!(src.dataset(key)?.shape() == [n, n]);
            for r in ties.dataset(key)?.read_raw::<f32>()?.chunks_exact(5) {
                if r[4] > 0.2 {
                    offsets.push([r[2] as i32, r[3] as i32]);
                }
            }
        }
        ensure!(offsets.len() >= 100);
        let shift = [0, 1].map(|axis| {
            offsets.sort_by_key(|r| r[axis]);
            offsets[offsets.len() / 2][axis]
        });
        let residual =
            |r: &[i32; 2]| ((r[0] - shift[0]) as f64).hypot((r[1] - shift[1]) as f64) * dx;
        let mut errors = offsets.iter().map(residual).collect::<Vec<_>>();
        errors.sort_by(f64::total_cmp);
        println!(
            "{} ties, shift {:?} cells, median / p90 residual {} / {} km",
            errors.len(),
            shift,
            errors[errors.len() / 2],
            errors[errors.len() * 9 / 10]
        );
        save_vec(&out, "early_shift_cells", &shift.map(f64::from))?;
        Some((src, shift))
    } else {
        None
    };
    // Accumulate matched 12 km means in linear power. Leave out alternating blocks in both axes.
    let block_size = if field { 24 } else { 48 };
    let nb = n.div_ceil(block_size);
    // Fit a common shift by correlating log-power differences on the same terrain.
    let mut shift = [0i32; 2];
    if field {
        let mut pairs = vec![];
        for (ch, key) in ["oc_power", "sc_power"].iter().enumerate() {
            let radar = f.dataset(key)?.read_raw::<f32>()?;
            let mut obs = vec![];
            for j in (180..n - 180).step_by(6) {
                for i in (180..n - 180).step_by(6) {
                    for (di, dj) in [(8, 0), (0, 8)] {
                        let get = |i, j| {
                            let (u, v) = xy(surface(i, j));
                            wide.at(u, v).map_or(f32::NAN, |w| wide.p[ch][w].ln())
                        };
                        let v = get(i, j) - get(i + di, j + dj);
                        if v.is_finite() {
                            obs.push((j * n + i, di + dj * n, v.clamp(-2., 2.)));
                        }
                    }
                }
            }
            let radar: Vec<_> = radar.into_iter().map(f32::ln).collect();
            let mut best = (-1., 0, 0);
            for (radius, stride, skip) in [(160, 4, 11), (6, 1, 1)] {
                let (_, x, y) = best;
                best = (-1., 0, 0);
                for dy in (y - radius..=y + radius).step_by(stride) {
                    for dx in (x - radius..=x + radius).step_by(stride) {
                        let (mut ab, mut aa, mut bb, mut count) = (0., 0., 0., 0);
                        for &(k, d, b) in obs.iter().step_by(skip) {
                            let i = (k as i32 + dy * n as i32 + dx) as usize;
                            let a = radar[i] - radar[i + d];
                            if a.is_finite() {
                                let a = a.clamp(-2., 2.);
                                ab += a * b;
                                aa += a * a;
                                bb += b * b;
                                count += 1;
                            }
                        }
                        let score = ab / (aa * bb).sqrt();
                        if count > 4000 / skip && score > best.0 {
                            best = (score, dx, dy)
                        }
                    }
                }
            }
            println!("{key} matched {best:?}");
            ensure!(best.0 > 0.1 && best.1.abs() < 160 && best.2.abs() < 160);
            pairs.push(best);
        }
        for axis in 0..2 {
            let [a, b] = [pairs[0], pairs[1]].map(|p| [p.1, p.2][axis]);
            ensure!((a - b).abs() <= 2, "inconsistent polarization shifts");
            shift[axis] = ((a + b) as f64 / 2.).round() as i32;
        }
        save_vec(&out, "source_offset_cells", &shift.map(f64::from))?;
    }
    let mut matched = Vec::new();
    for (ch, pol) in ["oc", "sc"].iter().enumerate() {
        let mut raw = f.dataset(&format!("{pol}_power"))?.read_raw::<f32>()?;
        if field {
            let src = raw.clone();
            for (i, q) in raw.iter_mut().enumerate() {
                let x = ((i % n) as i32 + shift[0]) as usize;
                let y = ((i / n) as i32 + shift[1]) as usize;
                *q = if x < n && y < n {
                    src[y * n + x]
                } else {
                    f32::NAN
                };
            }
        }
        if let Some((src, [sx, sy])) = &early {
            let data = src.dataset(&format!("{pol}_power"))?.read_raw::<f32>()?;
            let mut count = 0;
            let mut selected = vec![0u8; n * n];
            for j in 0..n {
                for i in 0..n {
                    let (x, y) = ((i as i32 - sx) as usize, (j as i32 - sy) as usize);
                    if x < n && y < n && data[y * n + x].is_finite() {
                        raw[j * n + i] = data[y * n + x];
                        selected[j * n + i] = 1;
                        count += 1;
                    }
                }
            }
            out.new_dataset::<u8>()
                .shape((n, n))
                .chunk((100, 100))
                .deflate(2)
                .create(format!("{pol}_early_input").as_str())?
                .write_raw(&selected)?;
            println!("{pol}: {count} early input cells before calibration mask");
        }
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
                if mask[w] & (1 << bit) == 0 || !wide.p[ch][w].is_finite() {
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
                let block = &mut blocks[(j / block_size) * nb + i / block_size];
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
                    ((i as f64 + 0.5) / block_size as f64 - 0.5).clamp(0., nb as f64 - 1.),
                    ((j as f64 + 0.5) / block_size as f64 - 0.5).clamp(0., nb as f64 - 1.),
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
    text(&out,"method","Full-dwell dual-polarization backscatter. Smooth per-channel transfer on matched 12 km blocks against the observed-incidence wide mosaic where this dwell contributes. Alternate blocks reserved for validation. Pixel size is sampling.")?;
    Ok(())
}
