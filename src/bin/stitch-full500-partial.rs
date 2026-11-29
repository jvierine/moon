//! Join whichever parts of a sub-tiled 500 m power-pooled patch exist so far into one
//! patch-look product; missing or unreadable parts stay unsupported (NaN).
//!
//! stitch-full500-partial PART_DIR OUTPUT_H5
//! Each part holds 15x15 pooled 500 m cells of a 16x16 grid of parts (240x240 cells, 120 km).
//! The output keeps per-look linear power in the layout read by plot-patch-looks.
use anyhow::{ensure, Result};
use hdf5::types::VarLenUnicode;
use lunar_sar::{read_vec, save_vec, text};
use std::path::PathBuf;

const TILES: usize = 16;
const CELLS: usize = 15;
const SIDE: usize = TILES * CELLS;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 3, "usage: stitch-full500-partial PART_DIR OUTPUT_H5");
    let dir = PathBuf::from(&a[1]);
    let axis: Vec<_> = (0..SIDE).map(|i| -60. + (i as f64 + 0.5) * 0.5).collect();
    let mut reference: Option<(Vec<f64>, Vec<f64>, String, String)> = None;
    let mut looks = 0;
    let mut power = Vec::new();
    let mut normalized = Vec::new();
    let mut present = 0;
    for index in 0..TILES * TILES {
        let path = dir.join(format!("part-{index:03}.h5"));
        // A part still being written is skipped, not guessed.
        let Ok(h) = hdf5::File::open(&path) else { continue };
        let Ok(times) = read_vec(&h, "utc_look_start_end_s") else { continue };
        let centre = read_vec(&h, "centre_lon_lat_deg")?;
        if reference.is_none() {
            looks = times.len() / 2;
            power = vec![f64::NAN; looks * SIDE * SIDE];
            normalized = power.clone();
            let attr = |k: &str| -> Result<String> {
                Ok(h.attr(k)?.read_scalar::<VarLenUnicode>()?.to_string())
            };
            reference = Some((times.clone(), centre.clone(), attr("terrain_label")?, attr("power_pooling")?));
        }
        let (t0, c0, _, _) = reference.as_ref().unwrap();
        ensure!(&times == t0 && &centre == c0, "part {index} is from a different product");
        let (x, y) = (index % TILES * CELLS, index / TILES * CELLS);
        for (key, offset) in [("pooled_east_km", x), ("pooled_north_km", y)] {
            let v = read_vec(&h, key)?;
            ensure!(
                v.len() == CELLS && v.iter().zip(&axis[offset..offset + CELLS]).all(|(a, b)| (a - b).abs() < 1e-9),
                "misregistered part {index}"
            );
        }
        for (key, dest) in [("pooled_look_power", &mut power), ("pooled_normalized_look_power", &mut normalized)] {
            let v = h.dataset(key)?.read_raw::<f64>()?;
            ensure!(v.len() == looks * CELLS * CELLS);
            for k in 0..looks {
                for r in 0..CELLS {
                    for c in 0..CELLS {
                        dest[(k * SIDE + y + r) * SIDE + x + c] = v[(k * CELLS + r) * CELLS + c];
                    }
                }
            }
        }
        present += 1;
    }
    let (times, centre, terrain, pooling) = reference.ok_or_else(|| anyhow::anyhow!("no readable parts"))?;
    ensure!(terrain.contains("LDEM_64"), "parts are not on the LOLA LDEM_64 surface");
    let out = PathBuf::from(&a[2]);
    let temp = out.with_extension("tmp.h5");
    let f = hdf5::File::create(&temp)?;
    f.new_dataset::<f64>().shape((looks, SIDE, SIDE)).create("look_power")?.write_raw(&power)?;
    f.new_dataset::<f64>().shape((looks, SIDE, SIDE)).create("normalized_look_power")?.write_raw(&normalized)?;
    save_vec(&f, "east_km", &axis)?;
    save_vec(&f, "north_km", &axis)?;
    save_vec(&f, "centre_lon_lat_deg", &centre)?;
    save_vec(&f, "utc_look_start_end_s", &times)?;
    text(&f, "surface_model", "Bilinearly interpolated LOLA LDEM_64 radial surface in Moon_ME (DE440 ME421-aligned frame)")?;
    text(&f, "power_pooling", &pooling)?;
    text(&f, "completeness", &format!("{present} of {} parts present; missing parts are NaN", TILES * TILES))?;
    drop(f);
    std::fs::rename(&temp, &out)?;
    println!("{present} of {} parts stitched", TILES * TILES);
    Ok(())
}
