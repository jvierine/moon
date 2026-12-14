//! Preserve the input fit and supply finite angular weights through the full observable disc.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, text};
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a.len() == 3, "fast-focus-law INPUT OUTPUT");
    let h = hdf5::File::open(&a[1])?;
    let mut data = read_vec(&h, "parameters")?;
    let measured: Vec<_> = data.iter().map(|v| u8::from(v.is_finite())).collect();
    scatter::complete_end_bins(&mut data)?;
    let out = hdf5::File::create_excl(&a[2])?;
    out.new_dataset_builder()
        .with_data(&data)
        .create("parameters")?;
    out.new_dataset_builder()
        .with_data(&measured)
        .create("original_finite_bins")?;
    text(&out,"use","Use for reversible per-pulse voltage weighting. Original finite bins retained. Normal-incidence continuation has zero slope at zero; the limb uses the last finite slope. Extrapolated weights are not new scattering measurements.")?;
    Ok(())
}
