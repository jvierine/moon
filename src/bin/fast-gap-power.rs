//! Resample measured gap patches into sparse paired OC and SC powers, retaining signed noise-subtracted estimates.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, spice::Spice, text};
use std::{collections::HashMap, path::Path};
#[allow(dead_code)]
#[path = "fast_support/noise.rs"]
mod noise;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
#[path = "fast_support/tx.rs"]
mod tx;
use surface::*;
#[derive(Default, Clone, Copy)]
struct Sum {
    power: [f64; 2],
    weight: f64,
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let overlap = a.get(9).is_some_and(|v| v == "--retain-overlap");
    ensure!(a.len()==9 || (overlap&&a.len()==10),"fast-gap-power PATCH_DIR DATA_ROOT OFFECHO_CONTROLS WINDOWS KERNEL_DIR CSPICE_LIB OUT_DIR WIDE_H5 [--retain-overlap]");
    let out = Path::new(&a[7]);
    std::fs::create_dir_all(out)?;
    let inputs: Vec<_> = std::env::split_paths(&a[1]).collect();
    let base = Path::new(&a[2]);
    let wide = hdf5::File::open(&a[8])?;
    let reach = wide
        .dataset("bistatic_spherical_horizon")?
        .read_raw::<u8>()?;
    ensure!(reach.len() == N * N);
    let prior = wide.dataset("contributing_dwells")?.read_raw::<u16>()?;
    let lines = std::fs::read_to_string(&a[4])? + "\nsouth 0 6400";
    let spice = Spice::new(&a[6], Path::new(&a[5]), "de440s.bsp")?;
    for line in lines.lines().filter(|s| !s.trim().is_empty()) {
        let mut words = line.split_whitespace();
        let name = words.next().unwrap();
        let start = words.next().unwrap().parse::<f64>()?;
        let end = words.next().unwrap().parse::<f64>()?;
        let south = name == "south";
        let day = if south { "20221020" } else { "20221018" };
        let st = hdf5::File::open(base.join(format!("root-{day}/sector-states.h5")))?;
        let all = views(&st)?;
        let fc = read_vec(&st, "carrier_hz")?[0];
        let vv: Vec<_> = all
            .iter()
            .filter(|(t, _)| *t >= start && *t <= end)
            .map(|r| r.1)
            .collect();
        let mean: V =
            std::array::from_fn(|i| vv.iter().map(|v| v.rx[i]).sum::<f64>() / vv.len() as f64);
        let floors = noise::Floor::new(
            &Path::new(&a[3])
                .join(day)
                .join("controls")
                .join(if south { "A" } else { name }),
            &all,
            start,
            end,
            fc,
        )?;
        let mut law = read_vec(
            &hdf5::File::open(base.join(format!("root-{day}/scattering-law.h5")))?,
            "parameters",
        )?;
        scatter::complete_end_bins(&mut law)?;
        let rr = scatter::law(45., &law);
        let tx = if south {
            let f = hdf5::File::open(base.join("centres/20221020-A.h5"))?;
            Some(tx::Transmit::new(
                &spice,
                fc,
                &read_vec(&f, "utc_start_end_s")?,
            )?)
        } else {
            None
        };
        let mut files = Vec::new();
        for input in &inputs {
            let oc = input.join(name).join("oc");
            if !oc.exists() {
                continue;
            }
            for f in std::fs::read_dir(&oc)? {
                let f = f?;
                files.push((f.path(), input.join(name).join("sc").join(f.file_name())));
            }
        }
        files.sort();
        let mut counts = [0u64; 2];
        let mut cells = HashMap::<u32, Sum>::new();
        for (path, sc) in files {
            let filename = path.file_name().unwrap();
            if !filename.to_string_lossy().starts_with("patch-")
                || filename.to_string_lossy().contains(".tmp")
            {
                continue;
            }

            if !sc.is_file() {
                continue;
            }
            let h = hdf5::File::open(&path)?;
            let pol = hdf5::File::open(sc)?;
            let ll = read_vec(&h, "centre_lon_lat_deg")?;
            ensure!(ll == read_vec(&pol, "centre_lon_lat_deg")?);
            let axis = read_vec(&h, "east_km")?;
            let m = axis.len();
            let dx = axis[1] - axis[0];
            let hw = m as f64 * dx / 2.;
            let power = [
                read_vec(&h, "normalized_look_power")?,
                read_vec(&pol, "normalized_look_power")?,
            ];
            ensure!(power.iter().all(|p| p.len() == m * m));
            let den = (read_vec(&h, "range_delay_s_per_km")?[0]
                * read_vec(&h, "doppler_rate_rad_per_km_s")?[0])
                .abs();
            if den <= 0. || !den.is_finite() {
                continue;
            }
            let ctr = direction(ll[0], ll[1]);
            let centre_density = floors.density(ctr);
            if centre_density <= 0. {
                continue;
            }
            let east = direction(ll[0] + 90., 0.);
            let north = direction(ll[0] + 180., 90. - ll[1]);
            let (u, v) = xy(ctr);
            let radius = (2.2 * hw).ceil() as i32;
            let tg = tx.as_ref().map_or(1., |t| t.gain(ctr.map(|x| x * R)));
            ensure!(tg > 0.);
            for y in
                (v.floor() as i32 - radius).max(-HALF)..=(v.ceil() as i32 + radius).min(HALF - 1)
            {
                for x in (u.floor() as i32 - radius).max(-HALF)
                    ..=(u.ceil() as i32 + radius).min(HALF - 1)
                {
                    let idx = ((y + HALF) as usize) * N + (x + HALF) as usize;
                    if reach[idx] == 0 || (!overlap && prior[idx] != 0) {
                        continue;
                    }
                    let p = pos(x as f64 + 0.5, y as f64 + 0.5);
                    let co = dot(p, ctr).clamp(-1., 1.);
                    if co < 0.997 {
                        continue;
                    }
                    let th = co.acos();
                    let scale = if th < 1e-10 { R } else { R * th / th.sin() };
                    let (e, n) = (scale * dot(p, east), scale * dot(p, north));
                    let (f, g) = ((e - axis[0]) / dx, (n - axis[0]) / dx);
                    if f < 0.
                        || g < 0.
                        || f >= (m - 1) as f64
                        || g >= (m - 1) as f64
                        || !vv.iter().any(|v| visible(p, *v))
                    {
                        continue;
                    }
                    let off = (g.floor() as usize) * m + f.floor() as usize;
                    let mut values = [0.; 2];
                    let mut sw = 0.;
                    for (j, b) in [(0, 1. - g.fract()), (1, g.fract())] {
                        for (i, c) in [(0, 1. - f.fract()), (1, f.fract())] {
                            let k = off + j * m + i;
                            let w = b * c;
                            if power.iter().all(|d| d[k].is_finite()) {
                                sw += w;
                                for z in 0..2 {
                                    values[z] += w * power[z][k];
                                }
                            }
                        }
                    }
                    if sw < 0.5 {
                        continue;
                    }
                    let angular = restore(p, mean, &law, rr);
                    let weight = (std::f64::consts::FRAC_PI_2 * e / hw).cos().powi(2)
                        * (std::f64::consts::FRAC_PI_2 * n / hw).cos().powi(2);
                    let density = den * floors.density(p) / centre_density;
                    if !(density.is_finite() && angular.is_finite() && angular > 0. && weight > 0.)
                    {
                        continue;
                    }
                    let acc = cells.entry(idx as u32).or_default();
                    acc.weight += weight;
                    for ch in 0..2 {
                        acc.power[ch] +=
                            weight * (values[ch] / sw - floors.level[ch] / angular) * density / tg;
                    }
                    counts[1] += 1;
                }
            }
            counts[0] += 1;
        }
        let mut pairs = cells.into_iter().collect::<Vec<_>>();
        pairs.sort_by_key(|p| p.0);
        if pairs.is_empty() {
            continue;
        }
        let h = hdf5::File::create(out.join(format!("{name}.h5")))?;
        h.new_dataset_builder()
            .with_data(&pairs.iter().map(|p| p.0).collect::<Vec<_>>())
            .create("index")?;
        for (ch, k) in ["oc_power", "sc_power"].iter().enumerate() {
            let data = pairs
                .iter()
                .map(|(_, s)| (s.power[ch] / s.weight) as f32)
                .collect::<Vec<_>>();
            h.new_dataset_builder().with_data(&data).create(*k)?;
        }
        if overlap {
            let footprint: Vec<_> = pairs.iter().map(|(_, s)| s.weight.min(1.) as f32).collect();
            h.new_dataset_builder()
                .with_data(&footprint)
                .create("footprint_weight")?;
        }
        save_vec(&h, "offecho_restored_power", &floors.level)?;
        text(&h,"method","Measured phase-focused paired patches. Surface-area density from patch delay and Doppler gradients. Independent off-echo dwell floor subtracted in linear power. Southern data include modelled Sanya transmit gain.")?;
        println!(
            "{name}: {} paired patches, {} additional dwell pixels; thermal {:.3e}/{:.3e}",
            counts[0],
            pairs.len(),
            floors.level[0],
            floors.level[1]
        );
    }
    Ok(())
}
