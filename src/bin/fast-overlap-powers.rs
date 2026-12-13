//! Compare the same 32 km terrain squares observed through different FAST pointings.
use anyhow::{ensure, Result};
use std::{collections::BTreeMap, path::Path};
#[path = "fast_support/radiometry.rs"]
mod radiometry;
type V = [f64; 3];
const R: f64 = 1737.4;
fn dot(x: V, y: V) -> f64 {
    x.into_iter().zip(y).map(|(a, b)| a * b).sum()
}
fn q(v: &mut [f64], f: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * f).round() as usize]
}
fn data(h: &hdf5::File, k: &str) -> Result<Vec<f64>> {
    Ok(h.dataset(k)?.read_raw()?)
}
#[derive(Clone, Copy)]
struct Look {
    d: usize,
    r: f64,
    p: [f64; 2],
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 4,
        "fast-overlap-powers REFERENCE_TILE_DIR GAIN_MODEL_H5 NEW_OUT_H5"
    );
    let dir = Path::new(&args[1]);
    let path = &args[3];
    let h = hdf5::File::open(&args[2])?;
    let field = radiometry::Field::load(&h)?;
    let centres = data(&h, "boresight_moon_me")?;
    let axes = data(&h, "plane_east_north_moon_me")?;
    let models = [data(&h, "oc_fit_db")?, data(&h, "sc_fit_db")?];
    ensure!(
        centres.len() == 36 && axes.len() == 6 && models.iter().all(|m| m.len() == 16),
        "unexpected gain model geometry"
    );
    let axes: [V; 2] = [axes[..3].try_into()?, axes[3..].try_into()?];
    let mut out = Vec::new();
    let (s, c) = (-5f64).to_radians().sin_cos();
    for (region, name) in [
        "fara", "jura", "cris", "arist", "canon", "humo", "mitch", "nico", "zucc",
    ]
    .into_iter()
    .enumerate()
    {
        let mut tiles = BTreeMap::<(i32, i32), Vec<Look>>::new();
        for d in 0..12 {
            let mut record = BTreeMap::new();
            let ctr: V = centres[3 * d..3 * d + 3].try_into()?;
            for (ch, pol) in ["oc", "sc"].into_iter().enumerate() {
                let dwell = format!("p{}-{}", 1 + d / 6, (b'A' + (d % 6) as u8) as char);
                let p = dir.join(format!("{dwell}-{name}-{pol}.h5"));
                if !p.exists() {
                    continue;
                }
                let map = hdf5::File::open(p)?;
                for t in data(&map, "tile_comparison")?.chunks_exact(6) {
                    if t[5] < 1000. || t[2] <= 0. {
                        continue;
                    }
                    let (x, y) = (t[0], t[1]);
                    let rr = (x * x + y * y) / (R * R);
                    let k = (1. - rr / 4.).max(0.).sqrt() / R;
                    let pos = [
                        (1. - rr / 2.) * c - k * y * s,
                        k * x,
                        (1. - rr / 2.) * s + k * y * c,
                    ];
                    let delta: V = std::array::from_fn(|i| (pos[i] - ctr[i]) * R / 350.);
                    let (a, b) = (dot(delta, axes[0]), dot(delta, axes[1]));
                    let r = a.hypot(b);
                    let m = &models[ch];
                    let correction = m[d]
                        + m[12] * a * a
                        + m[13] * b * b
                        + m[14] * 2. * a * b
                        + m[15] * r.powi(4);
                    let row = record.entry((x as i32, y as i32)).or_insert(Look {
                        d,
                        r: r * 350.,
                        p: [f64::NAN; 2],
                    });
                    row.p[ch] = 10. * t[2].log10()
                        + correction
                        + field.as_ref().map_or(0., |f| f.at(d, x, y));
                }
            }
            for (k, l) in record {
                if l.p.iter().all(|p| p.is_finite()) {
                    tiles.entry(k).or_default().push(l);
                }
            }
        }
        for ((x, y), looks) in tiles {
            for (i, a) in looks.iter().enumerate() {
                for b in &looks[i + 1..] {
                    if a.d % 6 == b.d % 6 {
                        continue;
                    }
                    let dist = a.r.max(b.r);
                    let oc = a.p[0] - b.p[0];
                    let sc = a.p[1] - b.p[1];
                    out.push([
                        region as f64,
                        x as f64,
                        y as f64,
                        a.d as f64,
                        b.d as f64,
                        dist,
                        oc,
                        sc,
                        oc - sc,
                    ]);
                }
            }
        }
    }
    ensure!(!out.is_empty());
    let h = hdf5::File::create_excl(path)?;
    h.new_dataset::<f64>()
        .shape((out.len(), 9))
        .create("region_xy_dwellpair_max_offset_oc_sc_ratio_db")?
        .write_raw(&out.concat())?;
    for (lo, hi) in [(0., 350.), (350., 600.), (600., 850.), (850., 1050.)] {
        let mut unique = BTreeMap::new();
        for r in &out {
            if r[5] >= lo && r[5] < hi {
                let k = (r[1] as i32, r[2] as i32);
                let v = unique
                    .entry(k)
                    .or_insert([Vec::new(), Vec::new(), Vec::new()]);
                for i in 0..3 {
                    v[i].push(r[6 + i].abs());
                }
            }
        }
        if unique.is_empty() {
            continue;
        }
        print!(
            "max offset {lo}..{hi} km, {} distinct 32 km terrain tiles",
            unique.len()
        );
        for i in 0..3 {
            let mut e = unique
                .values_mut()
                .map(|v| q(&mut v[i], 0.5))
                .collect::<Vec<_>>();
            print!(" median/P90 {:.2}/{:.2}", q(&mut e, 0.5), q(&mut e, 0.9));
        }
        println!();
    }
    Ok(())
}
