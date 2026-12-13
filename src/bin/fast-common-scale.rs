//! Put local and wide FAST products on the same overlap-adjusted 70 cm archive scale.
//! Estimate slowly varying residual gain using complete 32 km reference blocks.
use anyhow::{ensure, Context, Result};
use hdf5::types::VarLenUnicode;
use lunar_sar::{read_vec, save_vec, text};
use std::{collections::BTreeMap, fs, path::Path};
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
#[path = "fast_support/tie.rs"]
mod tie;
type Tile = (i32, i32);
#[derive(Clone, Copy)]
struct Ref {
    db: [f64; 2],
    count: usize,
}
fn fold(x: i32, y: i32) -> i32 {
    (7 * x.div_euclid(3) + 13 * y.div_euclid(3)).rem_euclid(5)
}
fn field(data: &BTreeMap<Tile, Ref>, x: f64, y: f64, excluded: Option<i32>) -> [f64; 2] {
    // A 64 km Gaussian averages local gain residuals over independent radar structures.
    let mut weight = 0.;
    let mut total = [0.; 2];
    let mut local = Vec::new();
    let (a, b) = ((x / 32.).floor() as i32, (y / 32.).floor() as i32);
    for j in b - 6..=b + 6 {
        for i in a - 6..=a + 6 {
            if excluded == Some(fold(i, j)) {
                continue;
            }
            let Some(r) = data.get(&(i, j)) else { continue };
            let r2 = ((i as f64 + 0.5) * 32. - x).powi(2) + ((j as f64 + 0.5) * 32. - y).powi(2);
            if r2 > 192f64.powi(2) {
                continue;
            }
            let w = (-0.5 * r2 / 64f64.powi(2)).exp();
            weight += w;
            for k in 0..2 {
                total[k] += w * r.db[k]
            }
            local.push((w, r.db));
        }
    }
    if weight == 0. {
        return [0.; 2];
    }
    let mut mean = total.map(|v| v / weight);
    for ch in 0..2 {
        let mut a = 0.;
        let mut b = 0.;
        for &(w, r) in &local {
            let h = w * (1.5 / (r[ch] - mean[ch]).abs().max(1.5));
            a += h * r[ch];
            b += h;
        }
        mean[ch] = a / (b + 0.5);
    }
    mean
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 7,
        "fast-common-scale WIDE NATIVE_DIR DWELL_COMPARISONS SOUTH_COMPARISONS MODEL NEW_OUT_DIR"
    );
    let dst = Path::new(&a[6]);
    fs::create_dir(dst)?;
    let h = hdf5::File::open(&a[5])?;
    let names = h
        .attr("reference_regions")?
        .read_scalar::<VarLenUnicode>()?;
    let db = read_vec(&h, "reference_adjustments_db")?;
    let mut offsets: BTreeMap<_, _> = names.as_str().split_whitespace().zip(db).collect();
    offsets.insert("spole", 0.);
    let wide = Raster::open(Path::new(&a[1]), ["oc_sigma0", "sc_sigma0"])?;
    let mut refs = BTreeMap::<Tile, Ref>::new();
    for (&region, &offset) in &offsets {
        let mut channel: [BTreeMap<Tile, (f64, f64)>; 2] = Default::default();
        let adjust = 10f64.powf(offset / 10.);
        for (ch, pol) in ["oc", "sc"].iter().enumerate() {
            let mut paths = Vec::new();
            for pass in 1..=2 {
                for dwell in 'A'..='F' {
                    paths.push(Path::new(&a[3]).join(format!("p{pass}-{dwell}-{region}-{pol}.h5")));
                }
            }
            if region == "spole" {
                paths.push(Path::new(&a[4]).join(format!("{region}-{pol}.h5")))
            }
            for p in paths {
                if !p.is_file() {
                    continue;
                }
                let m = hdf5::File::open(p)?;
                for row in read_vec(&m, "tile_comparison")?.chunks_exact(6) {
                    if row[5] < 1000. || row[3] <= 0. {
                        continue;
                    }
                    let key = ((row[0] / 32.).floor() as i32, (row[1] / 32.).floor() as i32);
                    let e = channel[ch].entry(key).or_insert((0., 0.));
                    if row[5] > e.1 {
                        *e = (row[3] * adjust, row[5]);
                    }
                }
            }
        }
        for (&(i, j), &(oc, _)) in &channel[0] {
            let Some(&(sc, _)) = channel[1].get(&(i, j)) else {
                continue;
            };
            let mut sum = [0.; 2];
            let mut count = 0;
            for v in 0..32 {
                for u in 0..32 {
                    let Some(k) = wide.at((32 * i + u) as f64 + 0.5, (32 * j + v) as f64 + 0.5)
                    else {
                        continue;
                    };
                    if !wide.p.iter().all(|z| z[k].is_finite()) {
                        continue;
                    }
                    for ch in 0..2 {
                        sum[ch] += wide.p[ch][k] as f64
                    }
                    count += 1;
                }
            }
            if count < 1000 || sum.iter().any(|v| *v <= 0.) {
                continue;
            }
            let obs = refs.entry((i, j)).or_insert(Ref {
                db: [0.; 2],
                count: 0,
            });
            for ch in 0..2 {
                obs.db[ch] += 10. * ([oc, sc][ch] * count as f64 / sum[ch]).log10();
            }
            obs.count += 1;
        }
    }
    for r in refs.values_mut() {
        for d in &mut r.db {
            *d /= r.count as f64
        }
    }
    ensure!(refs.len() > 100);
    let mut validation = Vec::new();
    for (&(i, j), r) in &refs {
        let (x, y) = ((i as f64 + 0.5) * 32., (j as f64 + 0.5) * 32.);
        let d = field(&refs, x, y, Some(fold(i, j)));
        validation.push([x, y, r.db[0], r.db[1], d[0], d[1]]);
    }
    for ch in 0..2 {
        let mut pre: Vec<_> = validation.iter().map(|r| r[2 + ch].abs()).collect();
        let mut post: Vec<_> = validation
            .iter()
            .map(|r| (r[2 + ch] - r[4 + ch]).abs())
            .collect();
        println!("channel {ch} independent 96 km holdout median absolute residual, {:.2} -> {:.2} dB ({} tiles)",median(&mut pre),median(&mut post),refs.len());
    }
    // Evaluate the smooth field on an 8 km lattice, then interpolate the multiplicative gain in dB.
    let n = wide.w;
    let height = wide.p[0].len() / n;
    let nx = n.div_ceil(8) + 1;
    let ny = height.div_ceil(8) + 1;
    let mut grid = vec![[0.; 2]; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            grid[j * nx + i] = field(
                &refs,
                wide.x + (8 * i) as f64,
                wide.y + (8 * j) as f64,
                None,
            );
        }
    }
    let path = dst.join("wide.h5");
    fs::copy(&a[1], &path)?;
    let out = hdf5::File::open_rw(&path)?;
    for (ch, key) in ["oc_sigma0", "sc_sigma0"].iter().enumerate() {
        let mut values = wide.p[ch].clone();
        for (k, p) in values.iter_mut().enumerate() {
            if !p.is_finite() {
                continue;
            }
            let (x, y) = (((k % n) as f64 + 0.5) / 8., ((k / n) as f64 + 0.5) / 8.);
            let i = x.floor() as usize;
            let j = y.floor() as usize;
            let (u, v) = (x.fract(), y.fract());
            let db = (1. - v) * ((1. - u) * grid[j * nx + i][ch] + u * grid[j * nx + i + 1][ch])
                + v * ((1. - u) * grid[(j + 1) * nx + i][ch] + u * grid[(j + 1) * nx + i + 1][ch]);
            *p *= 10f64.powf(db / 10.) as f32;
        }
        out.dataset(key)?.write_raw(&values)?
    }
    out.new_dataset::<f64>()
        .shape((validation.len(), 6))
        .create("spatial_gain_holdout_xy_observed_predicted_db")?
        .write_raw(&validation.concat())?;
    for (ch, k) in ["oc_spatial_gain_db", "sc_spatial_gain_db"]
        .into_iter()
        .enumerate()
    {
        out.new_dataset::<f32>()
            .shape((ny, nx))
            .deflate(2)
            .create(k)?
            .write_raw(&grid.iter().map(|r| r[ch] as f32).collect::<Vec<_>>())?
    }
    save_vec(&out, "spatial_gain_step_km", &[8.])?;
    text(&out,"regional_scale","Common 70 cm reference offsets applied before estimating the wide-field residual from finite, incidence-matched 32 km area means. Robust Gaussian smoothing with 64 km standard deviation. No correction beyond measured overlap support. South-pole reference retains its native scale.")?;
    for p in fs::read_dir(&a[2])? {
        let p = p?.path();
        if p.extension().and_then(|v| v.to_str()) != Some("h5") {
            continue;
        }
        let path = dst.join(p.file_name().unwrap());
        fs::copy(&p, &path)?;
        let h = hdf5::File::open_rw(path)?;
        let product = h
            .attr("reference_product")?
            .read_scalar::<VarLenUnicode>()?;
        let region = product.as_str().split('_').next().unwrap();
        let db = offsets.get(region).context("unknown reference region")?;
        for name in ["oc_sigma0", "sc_sigma0"] {
            let ds = h.dataset(name)?;
            let mut values = ds.read_raw::<f32>()?;
            let s = 10f64.powf(db / 10.) as f32;
            for v in &mut values {
                *v *= s
            }
            ds.write_raw(&values)?
        }
        save_vec(&h, "regional_reference_offset_db", &[*db])?;
        text(&h,"regional_scale","Both linear polarization channels use the common regional archive adjustment in regional_reference_offset_db, added after the local scale_and_validation_db fit.")?;
    }
    drop(out);
    tie::apply(dst)?;
    Ok(())
}
