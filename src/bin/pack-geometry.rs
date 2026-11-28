//! Exact integer storage for geometry coefficients already quantized to a recorded delay step.
use anyhow::{ensure, Result};
use lunar_sar::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let src = hdf5::File::open(&a[1])?;
    let dst = hdf5::File::create(&a[2])?;
    for key in src.member_names()? {
        if key == "surface_xyz_km" {
            continue;
        }
        let v = read_vec(&src, &key)?;
        if key == "point_delay_coefficients" {
            let q: Vec<i64> = v.iter().map(|x| (x / 1e-13).round() as i64).collect();
            ensure!(
                v.iter()
                    .zip(&q)
                    .all(|(a, b)| (a - *b as f64 * 1e-13).abs() < 1e-18),
                "coefficient was not on declared quantization grid"
            );
            dst.new_dataset_builder()
                .with_data(&q)
                .shuffle()
                .deflate(4)
                .create(key.as_str())?;
            save_vec(&dst, "point_delay_quantization_s", &[1e-13])?;
        } else if v.len() > 100 {
            dst.new_dataset_builder()
                .with_data(&v)
                .shuffle()
                .deflate(4)
                .create(key.as_str())?;
        } else {
            save_vec(&dst, &key, &v)?;
        }
    }
    for key in src.attr_names()? {
        let value = src
            .attr(&key)?
            .read_scalar::<hdf5::types::VarLenUnicode>()?;
        text(&dst, &key, value.as_str())?;
    }
    text(&dst,"transport_storage","Already-quantized delay coefficients stored exactly as int64*point_delay_quantization_s. Surface Cartesian XYZ omitted; full-precision latitude/longitude and sphere radius define the same points.")?;
    Ok(())
}
