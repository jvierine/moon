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
        a.len() == 3,
        "fast-polar-texture CALIBRATED_POLAR_FULL OUTPUT_RGB"
    );
    let h = hdf5::File::open(&a[1])?;
    let ll = read_vec(&h, "centre_lon_lat_deg")?;
    ensure!(
        (ll[0] - 5.5181).abs() < 1e-5
            && (ll[1] + 66.9198).abs() < 1e-5
            && read_vec(&h, "pixel_km")? == [0.25]
    );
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
