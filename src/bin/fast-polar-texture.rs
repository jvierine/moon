//! Losslessly select the native polar crop and encode the three viewer channels with the tile scales.
#[path = "fast_support/ratio.rs"]
mod ratio;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use ndarray::s;
fn encode(power: f64, lo: f64, hi: f64) -> u8 {
    if power.is_finite() && power > 0. {
        1 + (254. * ((10. * power.log10() - lo) / (hi - lo)).clamp(0., 1.)).round() as u8
    } else {
        0
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 3 || a.len() == 4 || (a.len() == 5 && a[2] == "field-81"),
        "fast-polar-texture CALIBRATED_POLAR_FULL OUTPUT_RGB [GRID_DIRECTORY]"
    );
    let h = hdf5::File::open(&a[1])?;
    if a.len() >= 4 && a[2].starts_with("field-") {
        return field(&h, a[2][6..].parse()?, &a[3], a.get(4));
    }
    let ll = read_vec(&h, "centre_lon_lat_deg")?;
    ensure!(
        (ll[0] - 5.5181).abs() < 1e-5
            && (ll[1] + 66.9198).abs() < 1e-5
            && read_vec(&h, "pixel_km")? == [0.25]
    );
    if a.len() == 4 {
        export_grid(&h, &a[3])?;
    }
    let ix = ((-150. - read_vec(&h, "x0_km")?[0]) * 4.).round() as usize;
    let iy = ((-790. - read_vec(&h, "y0_km")?[0]) * 4.).round() as usize;
    let get = |key: &str| -> Result<Vec<f32>> {
        Ok(h.dataset(key)?
            .read_slice_2d::<f32, _>(s![iy..iy + 1200, ix..ix + 1200])?
            .into_raw_vec())
    };
    let o = get("oc_sigma0")?;
    let s = get("sc_sigma0")?;
    let mut data = Vec::with_capacity(3 * o.len());
    let mut linear = [vec![], vec![], vec![]];
    for (pixel, (&x, &y)) in o.iter().zip(&s).enumerate() {
        let (u, v) = ratio::pair(&o, &s, 1200, pixel);
        let (x, y) = (x as f64, y as f64);
        for (i, (v, lo, hi)) in [
            (x, -58., 2.),
            (y, -58., 2.),
            (u as f64 / v as f64, -16., 22.),
        ]
        .into_iter()
        .enumerate()
        {
            data.push(encode(v, lo, hi));
            if v.is_finite() && v > 0. {
                linear[i].push(v);
            }
        }
    }
    for (i, q) in linear.iter_mut().enumerate() {
        let n = q.len();
        let v = q.select_nth_unstable_by(n / 2, f64::total_cmp).1;
        println!(
            "channel {i} native median {:.2} dB; {n} finite positive samples",
            10. * v.log10()
        );
    }
    std::fs::write(&a[2], data)?;
    Ok(())
}

// Keep the full dwell in its native equal-area grid. Ratio support crosses tile edges.
fn export_grid(h: &hdf5::File, path: &str) -> Result<()> {
    const W: usize = 6560;
    const T: usize = 820;
    for key in ["x0_km", "y0_km"] {
        ensure!(read_vec(h, key)? == [-820.]);
    }
    let load = |key: &str| -> Result<Vec<f32>> {
        let d = h.dataset(key)?;
        ensure!(d.shape() == [W, W]);
        Ok(d.read_raw()?)
    };
    let o = load("oc_sigma0")?;
    let s = load("sc_sigma0")?;
    std::fs::create_dir_all(path)?;
    for tile in 0..64 {
        let mut planes = [vec![0; T * T], vec![0; T * T], vec![0; T * T]];
        for i in 0..T * T {
            let k = (tile / 8 * T + i / T) * W + tile % 8 * T + i % T;
            let (a, b) = ratio::pair(&o, &s, W, k);
            planes[0][i] = encode(o[k] as f64, -58., 2.);
            planes[1][i] = encode(s[k] as f64, -58., 2.);
            planes[2][i] = encode(a as f64 / b as f64, -16., 22.);
        }
        for (ch, p) in planes.iter().enumerate() {
            std::fs::write(format!("{path}/{ch}-{tile}.bin"), p)?;
        }
    }
    Ok(())
}

fn field(h: &hdf5::File, id: usize, path: &str, fallback: Option<&String>) -> Result<()> {
    let w = if id == 81 {
        2560
    } else if id >= 70 {
        400
    } else {
        1800
    };
    ensure!(
        (64..82).contains(&id) && read_vec(h, "pixel_km")? == [if id >= 70 { 0.25 } else { 0.5 }]
    );
    let load = |key: &str| -> Result<Vec<f32>> {
        let d = h.dataset(key)?;
        ensure!(d.shape() == [w, w]);
        Ok(d.read_raw()?)
    };
    if id == 81 {
        ensure!(read_vec(h, "centre_lon_lat_deg")? == [185.5181, -86.]);
    }
    let o = load("oc_sigma0")?;
    let s = load("sc_sigma0")?;
    let mut planes = [vec![0; w * w], vec![0; w * w], vec![0; w * w]];
    for i in 0..w * w {
        let (a, b) = ratio::pair(&o, &s, w, i);
        planes[0][i] = encode(o[i] as f64, -58., 2.);
        planes[1][i] = encode(s[i] as f64, -58., 2.);
        planes[2][i] = encode(a as f64 / b as f64, -16., 22.);
    }
    std::fs::create_dir_all(path)?;
    for (ch, p) in planes.iter_mut().enumerate() {
        // Use only complete channel products. Never divide powers across reductions.
        if let Some(dir) = fallback {
            let other = std::fs::read(format!("{dir}/{ch}-{id}.bin"))?;
            ensure!(other.len() == p.len());
            for (v, old) in p.iter_mut().zip(other) {
                if *v == 0 {
                    *v = old;
                }
            }
        }
        let mut v: Vec<_> = p.iter().copied().filter(|&q| q > 0).collect();
        ensure!(!v.is_empty());
        v.sort_unstable();
        println!(
            "field {id} channel {ch} valid {} codes p10,50,90 {},{},{}",
            v.len(),
            v[v.len() / 10],
            v[v.len() / 2],
            v[v.len() * 9 / 10]
        );
        std::fs::write(format!("{path}/{ch}-{id}.bin"), p)?;
    }
    Ok(())
}
