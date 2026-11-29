use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let o = hdf5::File::create(&a[2])?;
    for k in [
        "pooled_look_power",
        "pooled_normalized_look_power",
        "pooled_east_km",
        "pooled_north_km",
        "centre_lon_lat_deg",
        "utc_look_start_end_s",
    ] {
        let v = read_vec(&h, k)?;
        save_vec(&o, k, &v)?;
        if k.contains("power") {
            ensure!(
                v.iter().all(|v| v.is_nan() || v.is_finite() && *v >= 0.),
                "invalid power"
            );
            let n = v.iter().filter(|v| v.is_finite()).count();
            println!("{k}: {n}/{} supported cells", v.len());
            ensure!(n == v.len(), "partial patch support");
        }
    }
    for k in ["look_weight_square", "normalized_noise_weight_square"] {
        let v = read_vec(&h, k)?;
        ensure!(
            v.iter().all(|v| v.is_finite() && *v > 0.),
            "incomplete aperture {k}"
        );
    }
    text(&o,"normalization","Per-pulse correction using the independently measured 300 kHz empirical law; raw power retained. Linear power pooled after native-bandwidth coherent focus.")?;
    Ok(())
}
