//! Compare selected dual-polarization coverage with the union of per-dwell maps.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use rustplotlib::*;

struct Grid {
    origin: [i64; 2],
    size: [usize; 2],
    pixel: f64,
    centre: Vec<f64>,
    paired: Vec<bool>,
}

fn read_grid(path: &str) -> Result<Grid> {
    let h = hdf5::File::open(path)?;
    let pixel = read_vec(&h, "pixel_km")?[0];
    ensure!(pixel.is_finite() && pixel > 0.);
    let origin = ["x0_km", "y0_km"]
        .into_iter()
        .map(|key| {
            let p = read_vec(&h, key)?[0] / pixel;
            ensure!((p - p.round()).abs() < 1e-6, "off-lattice {key} in {path}");
            Ok(p.round() as i64)
        })
        .collect::<Result<Vec<_>>>()?;
    let (oc, sc) = (h.dataset("oc_power")?, h.dataset("sc_power")?);
    let shape = oc.shape();
    ensure!(shape.len() == 2 && shape == sc.shape());
    let paired = oc
        .read_raw::<f32>()?
        .into_iter()
        .zip(sc.read_raw::<f32>()?)
        .map(|(o, s)| o.is_finite() && s.is_finite())
        .collect();
    Ok(Grid {
        origin: [origin[0], origin[1]],
        size: [shape[1], shape[0]],
        pixel,
        centre: read_vec(&h, "centre_lon_lat_deg")?,
        paired,
    })
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() >= 5,
        "usage: fast-coverage OUT_H5 OUT_PNG SELECTED_H5 DWELL_H5..."
    );
    let grid = read_grid(&args[3])?;
    let half = (1737.4 * 2_f64.sqrt() / grid.pixel).ceil() as i64;
    let width = (2 * half) as usize;
    let mut flags = vec![0u8; width * width];
    let mut add = |other: &Grid, flag| -> Result<()> {
        ensure!(
            other.centre == grid.centre && other.pixel == grid.pixel,
            "different map projections"
        );
        for (k, paired) in other.paired.iter().enumerate() {
            if !paired {
                continue;
            }
            let x = other.origin[0] + (k % other.size[0]) as i64;
            let y = other.origin[1] + (k / other.size[0]) as i64;
            if (-half..half).contains(&x) && (-half..half).contains(&y) {
                flags[(y + half) as usize * width + (x + half) as usize] |= flag;
            }
        }
        Ok(())
    };
    add(&grid, 2)?;
    for path in &args[4..] {
        add(&read_grid(path)?, 1)?;
    }
    let mut tally = [0u64; 4];
    for (k, flag) in flags.iter_mut().enumerate() {
        let x = (k % width) as f64 - half as f64 + 0.5;
        let y = (k / width) as f64 - half as f64 + 0.5;
        if x.hypot(y) * grid.pixel > 1737.4 * 2_f64.sqrt() {
            *flag = 255;
        } else {
            tally[*flag as usize] += 1;
        }
    }
    println!(
        "Lunar hemisphere: {} neither, {} dwell only, {} selected only, {} both",
        tally[0], tally[1], tally[2], tally[3]
    );
    let h = hdf5::File::create_excl(&args[1])?;
    h.new_dataset::<u8>()
        .shape((width, width))
        .deflate(2)
        .create("coverage")?
        .write_raw(&flags)?;
    save_vec(&h, "centre_lon_lat_deg", &grid.centre)?;
    save_vec(&h, "half_width_km", &[half as f64 * grid.pixel])?;
    save_vec(&h, "pixel_km", &[grid.pixel])?;
    text(&h, "coverage_codes", "0 neither, 1 per-dwell union only, 2 selected mosaic only, 3 both, 255 outside the projection hemisphere")?;

    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 157.,
        font_pt: 9.,
    });
    fig.height_mm = 163.;
    let rgb = [
        [255, 255, 255],
        [184, 188, 192],
        [206, 105, 25],
        [29, 71, 100],
        [244, 246, 248],
    ];
    let colours = ColorMap::new(
        rgb.into_iter()
            .map(|c| c.map(|v| f64::from(v) / 255.))
            .collect(),
    )?;
    let scale = fig.scale(Scale::new([0., 4.], Normalization::Linear, colours)?);
    let limit = half as f64 * grid.pixel;
    let e: Vec<_> = (0..=width).map(|i| i as f64 * grid.pixel - limit).collect();
    let values = flags
        .into_iter()
        .map(|flag| if flag == 255 { 4. } else { flag as f64 })
        .collect();
    let mut panel = Panel::new(
        Rect::new(22., 4., 130., 130.),
        Axes::new([-limit, limit], [-limit, limit], "East (km)", "North (km)"),
    );
    panel.push(Layer::Pcolormesh(Field::new(e.clone(), e, values, scale)?));
    fig.panels.push(panel);
    let mut bar = Colorbar::new(
        Rect::new(22., 146., 130., 2.5),
        scale,
        "Coverage code (0 neither, 1 dwell only, 2 selected only, 3 both, 4 off disk)".to_string(),
        vec![0., 1., 2., 3., 4.],
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(&args[2])?;
    Ok(())
}
