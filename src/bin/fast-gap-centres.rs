//! Place overlapping full-dwell focus patches on the holes in a measured equal-area mosaic.
use anyhow::{ensure, Result};
use lunar_sar::{cheby::nodes, read_vec, save_vec};
use std::{collections::BTreeMap, path::Path};
type V = [f64; 3];
const R: f64 = 1737.4;
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn unit(a: V) -> V {
    let n = dot(a, a).sqrt();
    a.map(|v| v / n)
}
fn normal(x: f64, y: f64) -> V {
    let (s, c) = (-5f64).to_radians().sin_cos();
    let rr = (x * x + y * y) / (R * R);
    let k = (1. - rr / 4.).sqrt() / R;
    [
        (1. - rr / 2.) * c - k * y * s,
        k * x,
        (1. - rr / 2.) * s + k * y * c,
    ]
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 6,
        "fast-gap-centres WIDE DATA_ROOT GAIN WINDOWS OUTPUT"
    );
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("contributing_dwells")?;
    let w = ds.shape()[1];
    let dwells = ds.read_raw::<u16>()?;
    let reach = h.dataset("bistatic_spherical_horizon")?.read_raw::<u8>()?;
    let x0 = read_vec(&h, "x0_km")?[0];
    let y0 = read_vec(&h, "y0_km")?[0];
    ensure!(read_vec(&h, "pixel_km")? == [1.]);
    let g = read_vec(&hdf5::File::open(&a[3])?, "boresight_moon_me")?;
    let mut looks = Vec::new();
    let mut names = Vec::new();
    let mut pointing = Vec::new();
    let window = std::fs::read_to_string(&a[4])?;
    for (day, tt) in [("20221018", window), ("20221020", "south 0 6400".into())] {
        let h = hdf5::File::open(Path::new(&a[2]).join(format!("root-{day}/sector-states.h5")))?;
        let frames = read_vec(&h, "frames")?;
        let nodes = nodes(13);
        for line in tt.lines() {
            let v: Vec<_> = line.split_whitespace().collect();
            let (start, end) = (v[1].parse::<f64>()?, v[2].parse::<f64>()?);
            let mut points = Vec::new();
            for (i, d) in frames.chunks_exact(36).enumerate() {
                let t = (i / 13) as f64 * 600. + (1. + nodes[i % 13]) * 300.;
                if (start..=end).contains(&t) {
                    let view = |base: usize| {
                        std::array::from_fn(|j| {
                            (0..3)
                                .map(|k| d[12 + 3 * k + j] * (d[base + k] - d[6 + k]))
                                .sum::<f64>()
                        })
                    };
                    points.push((view(0), view(30)));
                }
            }
            let ctr = if day == "20221018" {
                g[3 * looks.len()..3 * looks.len() + 3].try_into()?
            } else {
                let (s, c) = (-78.52f64).to_radians().sin_cos();
                let (lo, co) = 2.17f64.to_radians().sin_cos();
                [c * co, c * lo, s]
            };
            names.push(v[0].to_owned());
            pointing.push(ctr);
            looks.push(points);
        }
    }
    // Every occupied 32 km square receives a 128 km patch. The extra width covers
    // projection distortion near the limb, overlap with calibrated terrain, and an inward centre shift.
    let mut cells = BTreeMap::new();
    for (i, &valid) in reach.iter().enumerate() {
        if valid == 0 || dwells[i] != 0 {
            continue;
        }
        let (x, y) = (i % w, i / w);
        let key = (x / 32, y / 32);
        let dist = ((x % 32) as f64 - 15.5).hypot((y % 32) as f64 - 15.5);
        let e = cells.entry(key).or_insert((dist, x, y));
        if dist < e.0 {
            *e = (dist, x, y)
        }
    }
    let out = Path::new(&a[5]);
    std::fs::create_dir_all(out)?;
    let mut groups = vec![Vec::new(); names.len()];
    for (_, (_, x, y)) in cells {
        let p = normal(x0 + x as f64 + 0.5, y0 + y as f64 + 0.5);
        let best = looks
            .iter()
            .enumerate()
            .filter_map(|(d, v)| {
                let visible = v
                    .iter()
                    .filter(|(rx, tx)| dot(p, *rx) > R && dot(p, *tx) > R)
                    .count();
                if visible == 0 {
                    return None;
                }
                let rx = unit(v[v.len() / 2].0);
                let delta: V = std::array::from_fn(|i| p[i] - pointing[d][i]);
                let offset2 = (dot(delta, delta) - dot(delta, rx).powi(2)).max(0.) * R * R;
                Some((
                    d,
                    -offset2 / (2. * 350f64.powi(2)) + (visible as f64 / v.len() as f64).ln(),
                ))
            })
            .max_by(|a, b| a.1.total_cmp(&b.1));
        let Some((d, _)) = best else { continue };
        let view = unit(looks[d][looks[d].len() / 2].0);
        let towards = (0.022 - dot(p, view)).clamp(0., 0.03);
        let q = unit(std::array::from_fn(|i| p[i] + towards * view[i]));
        groups[d].push((q[1].atan2(q[0]).to_degrees(), q[2].asin().to_degrees()));
    }
    for (d, pts) in groups.iter().enumerate() {
        println!("{} {} centres", names[d], pts.len());
        for (b, chunk) in pts.chunks(8).enumerate() {
            let h = hdf5::File::create_excl(out.join(format!("{}-{b:03}.h5", names[d])))?;
            for (k, vals) in [
                ("lon_deg", chunk.iter().map(|p| p.0).collect::<Vec<_>>()),
                ("lat_deg", chunk.iter().map(|p| p.1).collect()),
                (
                    "index",
                    (0..chunk.len()).map(|i| (8 * b + i) as f64).collect(),
                ),
            ] {
                save_vec(&h, k, &vals)?
            }
        }
    }
    Ok(())
}
