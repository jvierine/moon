use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let normalized = a.get(2).map(String::as_str) == Some("--normalized");
    let h = hdf5::File::open(p.join(if normalized {
        "focused-normalized.h5"
    } else {
        "focused-maps.h5"
    }))?;
    let ids = h.dataset("nested_index")?.read_raw::<u64>()?;
    let power = read_vec(&h, "focused_power")?;
    let noise = read_vec(&h, "noise_power")?[0];
    let depth = read_vec(&h, "healpix_order")?[0] as u8;
    let u: [f64; 3] = read_vec(&h, "mid_view_unit")?.try_into().unwrap();
    let e0 = [-u[1], u[0], 0.];
    let en = dot(e0, e0).sqrt();
    let e = e0.map(|x| x / en);
    let n = [
        u[1] * e[2] - u[2] * e[1],
        u[2] * e[0] - u[0] * e[2],
        u[0] * e[1] - u[1] * e[0],
    ];
    let mut values = std::collections::BTreeMap::<u64, (f64, u64)>::new();
    let shift = 4;
    let display_depth = depth - 2;
    for (j, id) in ids.iter().enumerate() {
        let e = values.entry(id >> shift).or_insert((0., 0));
        if power[j].is_finite() {
            e.0 += power[j] / noise;
            e.1 += 1;
        }
    }
    let mut levels: Vec<f64> = values
        .values()
        .filter(|(_, n)| *n > 0)
        .map(|(s, n)| 10. * (s / *n as f64).log10())
        .filter(|x| x.is_finite())
        .collect();
    levels.sort_by(f64::total_cmp);
    let lo = (levels[levels.len() / 100] / 5.).floor() * 5.;
    let hi = (levels[levels.len() * 99 / 100] / 5.).ceil() * 5.;
    let m = 601;
    let mut z = Vec::with_capacity(m * m);
    for iy in 0..m {
        let y = -1.02 + (iy as f64 + 0.5) * 2.04 / m as f64;
        for ix in 0..m {
            let x = -1.02 + (ix as f64 + 0.5) * 2.04 / m as f64;
            let r = x * x + y * y;
            if r >= 1. {
                z.push(f64::NAN);
                continue;
            }
            let q = (1. - r).sqrt();
            let v = [0, 1, 2].map(|k| e[k] * x + n[k] * y + u[k] * q);
            let id = cdshealpix::nested::hash(
                display_depth,
                v[1].atan2(v[0]).rem_euclid(std::f64::consts::TAU),
                v[2].asin(),
            );
            let value = values
                .get(&id)
                .map(|(s, n)| 10. * (s / *n as f64).log10())
                .unwrap_or(f64::NAN);
            z.push(value);
        }
    }
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 190.;
    f.height_mm = 180.;
    f.raster_dpi = 160.;
    let sc = f.scale(Scale::new(
        [lo, hi],
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    let ax = Axes::new(
        [-1.02, 1.02],
        [-1.02, 1.02],
        "Projected lunar east (lunar radii)",
        "Projected lunar north (lunar radii)",
    );
    let rect = Rect::new(24., 15., 140., 140.);
    let mut panel = Panel::new(rect, ax);
    let edges: Vec<_> = (0..=m)
        .map(|i| -1.02 + i as f64 * 2.04 / m as f64)
        .collect();
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, z, sc)?));
    f.panels.push(panel);
    f.colorbars.push(Colorbar::new(
        Rect::new(166., 15., 3., 140.),
        sc,
        if normalized {
            "Normalized power / reference noise (dB)"
        } else {
            "Focused power / noise (dB)"
        },
        (lo as i32..=hi as i32)
            .filter(|i| i % 10 == 0)
            .map(|i| i as f64)
            .collect(),
    ));
    f.save(p.join(if normalized {
        "focused-full-moon-normalized.png"
    } else {
        "focused-full-moon.png"
    }))?;
    println!("Rendered {} focused cells, power-averaged 16 cells per display cell; display order {display_depth}; scale {lo:.2}..{hi:.2} dB",ids.len());
    Ok(())
}
