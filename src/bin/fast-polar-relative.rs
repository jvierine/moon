//! Uncalibrated October 20 aperture in the original 300 km figure coordinates.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use ndarray::s;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 3,
        "fast-polar-relative NATIVE_H5 RELATIVE_RGB"
    );
    let h = hdf5::File::open(&args[1])?;
    ensure!(
        read_vec(&h, "centre_lon_lat_deg")? == [5.5181, -66.9198]
            && read_vec(&h, "half_width_km")? == [820.]
            && read_vec(&h, "pixel_km")? == [0.25]
    );
    let mut rgb = vec![0u8; 1200 * 1200 * 3];
    for (ch, name) in ["oc_power", "sc_power"].iter().enumerate() {
        let map = h
            .dataset(name)?
            .read_slice_2d::<f32, _>(s![120..1320, 2680..3880])?;
        let mut values: Vec<_> = map
            .iter()
            .copied()
            .filter(|v| v.is_finite() && *v > 0.)
            .collect();
        let n = values.len();
        ensure!(n > 1_000_000);
        let med = *values.select_nth_unstable_by(n / 2, f32::total_cmp).1;
        println!("{name} positive {n}, median {med}");
        for (i, &v) in map.iter().enumerate() {
            if v.is_finite() && v > 0. {
                let db = 10. * (v / med).log10();
                rgb[3 * i + ch] = 1 + ((db + 25.) * 254. / 50.).clamp(0., 254.).round() as u8;
            }
        }
    }
    std::fs::write(&args[2], rgb)?;
    Ok(())
}
