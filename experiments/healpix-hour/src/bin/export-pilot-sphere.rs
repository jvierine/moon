//! Export a display texture from the central-sector pilot fit.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::{collections::HashMap, path::Path};
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    let root = Path::new(&args[1]);
    let h = hdf5::File::open(
        root.join(
            std::env::args_os()
                .nth(2)
                .unwrap_or_else(|| "central-pilot-fit.h5".into()),
        ),
    )?;
    let order = h.dataset("healpix_order")?.read_raw::<u8>()?;
    ensure!(order.iter().all(|&v| v <= 29));
    let ids = h.dataset("nested_index")?.read_raw::<u64>()?;
    let power = read_vec(&h, "surface_power")?;
    let map: HashMap<_, _> = order.iter().copied().zip(ids).zip(power).collect();
    let max_order = *order
        .iter()
        .max()
        .ok_or_else(|| anyhow::anyhow!("no fitted cells"))?;
    let layer = cdshealpix::nested::get(max_order);
    let mut rgba = Vec::with_capacity(1440 * 720 * 4);
    let mut db_texture = Vec::with_capacity(1440 * 720 * 4);
    for y in 0..720 {
        let lat = ((y as f64 + 0.5) / 720. - 0.5) * std::f64::consts::PI;
        for x in 0..1440 {
            let lon = ((x as f64 + 0.5) / 1440. - 0.5) * std::f64::consts::TAU;
            let id = layer.hash(lon, lat);
            if let Some(&value) = (0..=max_order)
                .rev()
                .find_map(|o| map.get(&(o, id >> (2 * (max_order - o)))))
            {
                let gray = ((10. * value.log10() - 23.25) / 19.05 * 255.).clamp(0., 255.) as u8;
                rgba.extend([gray, 255, 0, 0]);
                db_texture.extend((10. * value.log10() as f32).to_le_bytes());
            } else {
                rgba.extend([0; 4]);
                db_texture.extend(f32::NAN.to_le_bytes());
            }
        }
    }
    std::fs::write(root.join("pilot-viewer/coverage.bin"), rgba)?;
    std::fs::write(root.join("pilot-viewer/power-db.bin"), db_texture)?;
    if !h.link_exists("residual_power") {
        return Ok(());
    }
    let residual = read_vec(&h, "residual_power")?;
    let prediction = read_vec(&h, "predicted_power")?;
    let rms_ratio = (residual.iter().map(|v| v * v).sum::<f64>()
        / residual
            .iter()
            .zip(prediction)
            .map(|(r, p)| (r + p).powi(2))
            .sum::<f64>())
    .sqrt();
    println!("Residual RMS / observed RMS: {rms_ratio:.3}");
    Ok(())
}
