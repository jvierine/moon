//! October FAST Doppler equator coverage audit. Distances are in km.
#![allow(dead_code)]
#[path = "fast_support/gain.rs"]
mod gain;
use anyhow::Result;
use std::path::Path;

#[path = "fast_support/fold.rs"]
mod fold;
#[path = "patch_support/scatter.rs"]
mod scatter;
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    anyhow::ensure!(
        args.len() == 6,
        "fast-fold-coverage DATA_ROOT SOUTH_WIDE SPARSE_DIR RX_MODEL RELATIVE_GAIN"
    );
    let root = Path::new(&args[1]);
    let mut beams = vec![];
    for day in ["20221018", "20221020"] {
        let mut v = views(&hdf5::File::open(
            root.join(format!("root-{day}/sector-states.h5")),
        )?)?;
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let win = if day.ends_with("18") {
            std::fs::read_to_string(root.join("centres/20221018-one/windows.txt"))?
        } else {
            "south 0 6400".into()
        };
        for line in win.lines() {
            let l: Vec<_> = line.split_whitespace().collect();
            let a: f64 = l[1].parse()?;
            let b: f64 = l[2].parse()?;
            let f: Vec<_> = v.iter().filter(|q| q.0 >= a && q.0 <= b).collect();
            beams.push((f[0].1, f.last().unwrap().1));
        }
    }
    let south = Raster::open(Path::new(&args[2]), ["oc_power", "sc_power"])?;
    // October 18 mean bistatic direction, MOON_ME.
    let center = [0.99328396, -0.01454444, -0.11478427];
    let (x, y) = xy(center);
    println!("centre {x} {y}");
    let dist = |p: V, j: usize| R * fold::sine(p, beams[j].0, beams[j].1).asin();
    // Sample an 11 km swath about the two middle dwells' minimax fold.
    // Count geometric alternatives with paired powers, before testing radiometry.
    let mut sites = vec![];
    for dx in -1850i32..=1850 {
        let mut best = (f64::INFINITY, 0);
        for dy in -200..=200 {
            let p = pos(x + dx as f64, y + dy as f64);
            let r = dist(p, 5).max(dist(p, 6));
            if r < best.0 {
                best = (r, dy)
            }
        }
        for dy in -5..=5 {
            let u = (x + dx as f64).floor() + 0.5;
            let v = (y + (best.1 + dy) as f64).floor() + 0.5;
            sites.push((dx.abs(), u, v, cell(u, v).unwrap(), 0f64, 0f64, false));
        }
    }
    let gain = gain::Gain::open(&args[4], &args[5])?;
    for (j, name) in [
        "p1-A", "p1-B", "p1-C", "p1-D", "p1-E", "p1-F", "p2-A", "p2-B", "p2-C", "p2-D", "p2-E",
        "p2-F", "south",
    ]
    .iter()
    .enumerate()
    {
        let extra: std::collections::HashSet<u32> =
            hdf5::File::open(Path::new(&args[3]).join(format!("{name}.h5")))?
                .dataset("index")?
                .read_raw::<u32>()?
                .into_iter()
                .collect();
        let raw = if j < 12 {
            Some(Raster::open(
                &root.join(format!("o18raw/cmp-{name}.h5")),
                ["oc_power", "sc_power"],
            )?)
        } else {
            None
        };
        let m = raw.as_ref().unwrap_or(&south);
        for (_, u, v, k, max, good, s) in &mut sites {
            if extra.contains(&(*k as u32))
                || m.at(*u, *v)
                    .is_some_and(|i| m.p.iter().all(|z| z[i].is_finite()))
            {
                if j == 12 {
                    *s = true;
                    continue;
                }
                let p = pos(*u, *v);
                let d = dist(p, j);
                *max = max.max(d);
                if gain.correction(j, p).1 > 0.1 {
                    *good = good.max(d);
                }
            }
        }
    }
    for (a, b) in [(0, 50), (50, 150), (150, 400), (400, 900), (900, 1851)] {
        let t: Vec<_> = sites.iter().filter(|r| r.0 >= a && r.0 < b).collect();
        println!(
            "{a}-{b} km n {} south {} alternate >50 km {} weight>0.1 {} >15km {}",
            t.len(),
            t.iter().filter(|r| r.6).count(),
            t.iter().filter(|r| r.4 > 50.).count(),
            t.iter().filter(|r| r.5 > 50.).count(),
            t.iter().filter(|r| r.4 > 15.).count()
        );
    }
    Ok(())
}
