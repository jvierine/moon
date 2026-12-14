//! Fit relative dwell offsets from co-registered, beam-selected FAST OC maps.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use std::path::Path;

struct Grid {
    path: String,
    x: i64,
    y: i64,
    width: usize,
    height: usize,
    power: Vec<f32>,
}

impl Grid {
    fn value(&self, x: i64, y: i64) -> f64 {
        f64::from(self.power[(y - self.y) as usize * self.width + (x - self.x) as usize])
    }
}

fn median(values: &mut [f64]) -> f64 {
    let i = values.len() / 2;
    *values.select_nth_unstable_by(i, f64::total_cmp).1
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() >= 4,
        "usage: fast-dwell-overlap OUTPUT DWELL_H5 DWELL_H5 ..."
    );
    let mut grids: Vec<Grid> = Vec::new();
    let mut reference = None;
    for path in &args[2..] {
        let h = hdf5::File::open(path)?;
        let px = read_vec(&h, "pixel_km")?[0];
        let mut geo = read_vec(&h, "centre_lon_lat_deg")?;
        geo.push(px);
        ensure!(px.is_finite() && px > 0.);
        ensure!(
            geo == *reference.get_or_insert(geo.clone()),
            "different coordinate system"
        );
        let cells = |key| -> Result<i64> {
            let x = read_vec(&h, key)?[0] / px;
            ensure!(
                (x - x.round()).abs() < 1e-6,
                "grid origin off the common lattice"
            );
            Ok(x.round() as i64)
        };
        let ds = h.dataset("oc_power")?;
        let shape = ds.shape();
        ensure!(shape.len() == 2 && shape.iter().all(|n| *n > 0));
        grids.push(Grid {
            path: Path::new(path)
                .file_stem()
                .unwrap()
                .to_string_lossy()
                .into(),
            x: cells("x0_km")?,
            y: cells("y0_km")?,
            width: shape[1],
            height: shape[0],
            power: ds.read_raw()?,
        });
    }
    let mut edges = Vec::new();
    for (j, b) in grids.iter().enumerate() {
        for (i, a) in grids[..j].iter().enumerate() {
            let (x0, y0) = (a.x.max(b.x), a.y.max(b.y));
            let x1 = (a.x + a.width as i64).min(b.x + b.width as i64);
            let y1 = (a.y + a.height as i64).min(b.y + b.height as i64);
            let mut tiles = Vec::new();
            for y in (y0..y1).step_by(48) {
                for x in (x0..x1).step_by(48) {
                    let mut ratios = Vec::new();
                    let (mut sa, mut sb, mut aa, mut bb, mut ab) = (0., 0., 0., 0., 0.);
                    for ty in (y..(y + 48).min(y1)).step_by(3) {
                        for tx in (x..(x + 48).min(x1)).step_by(3) {
                            let (u, v) = (a.value(tx, ty), b.value(tx, ty));
                            if u.is_finite() && v.is_finite() && u > 0. && v > 0. {
                                let (u, v) = (10. * u.log10(), 10. * v.log10());
                                ratios.push(v - u);
                                sa += u;
                                sb += v;
                                aa += u * u;
                                bb += v * v;
                                ab += u * v;
                            }
                        }
                    }
                    let n = ratios.len() as f64;
                    let r = (ab - sa * sb / n) / ((aa - sa * sa / n) * (bb - sb * sb / n)).sqrt();
                    if n >= 128. && r >= 0.3 {
                        tiles.push(median(&mut ratios));
                    }
                }
            }
            if tiles.len() >= 8 {
                let d = median(&mut tiles);
                let count = tiles.len();
                for v in &mut tiles {
                    *v = (*v - d).abs();
                }
                let sigma = (1.4826 * median(&mut tiles)).max(0.25);
                println!(
                    "{} {} {count} tiles, {d:+.2} dB, robust spread {sigma:.2} dB",
                    a.path, b.path
                );
                edges.push((i, j, d, count as f64 / sigma.powi(2)));
            }
        }
    }
    let mut component: Vec<_> = (0..grids.len()).collect();
    for _ in 1..grids.len() {
        for &(i, j, _, _) in &edges {
            let root = component[i].min(component[j]);
            component[i] = root;
            component[j] = root;
        }
    }
    let roots = (0..grids.len()).filter(|i| component[*i] == *i).count();
    println!("{roots} connected components, each with its own reference scale");
    ensure!(!edges.is_empty(), "no qualified pairs");
    let mut offsets = vec![0.; grids.len()];
    for _ in 0..400 {
        let mut delta: f64 = 0.;
        for k in (1..grids.len()).filter(|k| component[*k] != *k) {
            let (mut sum, mut weight) = (0., 0.);
            for &(i, j, d, w) in &edges {
                let robust = w / (1. + ((offsets[j] - offsets[i] - d) / 1.5_f64).powi(2)).sqrt();
                if j == k {
                    sum += robust * (offsets[i] + d);
                    weight += robust;
                }
                if i == k {
                    sum += robust * (offsets[j] - d);
                    weight += robust;
                }
            }
            let fitted = sum / weight;
            delta = delta.max((offsets[k] - fitted).abs());
            offsets[k] = fitted;
        }
        if delta < 1e-8 {
            break;
        }
    }
    let mut residual: Vec<_> = edges
        .iter()
        .map(|&(i, j, d, _)| (offsets[j] - offsets[i] - d).abs())
        .collect();
    println!(
        "{} overlaps; median absolute closure residual {:.2} dB",
        edges.len(),
        median(&mut residual)
    );
    for (i, grid) in grids.iter().enumerate() {
        println!(
            "{} correction {:+.2} dB, reference {}",
            grid.path, -offsets[i], grids[component[i]].path
        );
    }
    let out = hdf5::File::create_excl(&args[1])?;
    text(
        &out,
        "dwell_order",
        &grids
            .iter()
            .map(|g| g.path.as_str())
            .collect::<Vec<_>>()
            .join(" "),
    )?;
    text(&out, "method", "Relative OC offsets from median power ratios in correlated overlap tiles; each connected component has a separate fixed reference.")?;
    save_vec(
        &out,
        "power_correction_db",
        &offsets.iter().map(|x| -*x).collect::<Vec<_>>(),
    )?;
    save_vec(
        &out,
        "reference_dwell_index",
        &component.iter().map(|i| *i as f64).collect::<Vec<_>>(),
    )?;
    let records: Vec<_> = edges
        .into_iter()
        .flat_map(|(i, j, d, w)| [i as f64, j as f64, d, w])
        .collect();
    out.new_dataset::<f64>()
        .shape((records.len() / 4, 4))
        .create("overlaps")?
        .write_raw(&records)?;
    Ok(())
}
