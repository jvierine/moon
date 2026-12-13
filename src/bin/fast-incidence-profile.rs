//! Compare per-dwell FAST radiometry near the bistatic specular point to the focusing law.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use rustplotlib::*;
use std::{collections::BTreeMap, path::Path};
#[path = "fast_support/gain.rs"]
mod gain;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn unit(v: V) -> V {
    v.map(|x| x / dot(v, v).sqrt())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 8,
        "fast-incidence-profile DATA_ROOT GAIN_FIELD OVERLAP WINDOWS WIDE_H5 OUT_H5 FIGURE"
    );
    let root = Path::new(&a[1]);
    let gains = gain::Gain::open(&a[2], &a[3])?;
    let st = hdf5::File::open(root.join("root-20221018/sector-states.h5"))?;
    let frames = views(&st)?;
    let mut law = read_vec(
        &hdf5::File::open(root.join("root-20221018/scattering-law.h5"))?,
        "parameters",
    )?;
    scatter::complete_end_bins(&mut law)?;
    let rr = scatter::law(45., &law);
    let wide = Raster::open(Path::new(&a[5]), ["oc_sigma0", "sc_sigma0"])?;
    let mut samples = Vec::new();
    let mut annuli: Vec<[Vec<f64>; 2]> = (0..41).map(|_| [Vec::new(), Vec::new()]).collect();
    let mut displayed = annuli.clone();
    for (d, line) in std::fs::read_to_string(&a[4])?
        .lines()
        .filter(|l| !l.trim().is_empty())
        .enumerate()
    {
        let w: Vec<_> = line.split_whitespace().collect();
        let (t0, t1) = (w[1].parse::<f64>()?, w[2].parse::<f64>()?);
        let vv: Vec<_> = frames
            .iter()
            .filter(|(t, _)| *t >= t0 && *t <= t1)
            .collect();
        let rx =
            std::array::from_fn(|i| vv.iter().map(|(_, v)| v.rx[i]).sum::<f64>() / vv.len() as f64);
        let tx =
            std::array::from_fn(|i| vv.iter().map(|(_, v)| v.tx[i]).sum::<f64>() / vv.len() as f64);
        let map = Raster::open(
            &root.join(format!("o18raw/cmp-{}.h5", w[0])),
            ["oc_power", "sc_power"],
        )?;
        let mut blocks = BTreeMap::<(i32, i32, usize), [f64; 6]>::new();
        for i in (0..map.p[0].len()).step_by(3) {
            let (x, y) = map.coords(i);
            if x.hypot(y) > 1850. {
                continue;
            }
            let p = pos(x, y);
            let sight = |origin| unit(minus(origin, p.map(|v| v * R)));
            let (r, t) = (sight(rx), sight(tx));
            let normal = unit(std::array::from_fn(|k| r[k] + t[k]));
            let ang = dot(normal, p).clamp(-1., 1.).acos().to_degrees();
            if ang >= 41. || !(0..2).all(|ch| map.p[ch][i].is_finite()) {
                continue;
            }
            let (g, weight) = gains.correction(d, p);
            if weight < 0.025 {
                continue;
            }
            let b = blocks
                .entry((
                    (x / 16.).floor() as i32,
                    (y / 16.).floor() as i32,
                    ang.floor() as usize,
                ))
                .or_default();
            let j = wide.at(x, y).unwrap();
            if !wide.p.iter().all(|v| v[j].is_finite()) {
                continue;
            }
            b[0] += 1.;
            b[1] += ang;
            for ch in 0..2 {
                b[2 + ch] += map.p[ch][i] as f64 * restore(p, rx, &law, rr) * g[ch];
                b[4 + ch] += wide.p[ch][j] as f64;
            }
        }
        for ((x, y, k), b) in blocks {
            if b[0] < 15. || b[2..].iter().any(|v| *v <= 0.) {
                continue;
            }
            let db = |i: usize| 10. * (b[i] / b[0]).log10();
            for ch in 0..2 {
                annuli[k][ch].push(db(2 + ch));
                displayed[k][ch].push(db(4 + ch));
            }
            samples.extend([
                d as f64,
                x as f64,
                y as f64,
                b[0],
                b[1] / b[0],
                db(2),
                db(3),
                db(4),
                db(5),
            ]);
        }
    }
    let h = hdf5::File::create(&a[6])?;
    h.new_dataset::<f64>()
        .shape((samples.len() / 9, 9))
        .create("dwell_xy_count_angle_sigma0_oc_sc_wide_oc_sc_db")?
        .write_raw(&samples)?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 192.,
        font_pt: 9.,
    });
    f.height_mm = 91.;
    let mut p = Panel::new(
        Rect::new(21., 12., 151., 56.),
        Axes::new(
            [0., 40.],
            [-48., 2.],
            "Bistatic incidence angle (degrees)",
            "Median backscatter (dB)",
        ),
    );
    let mut bins = Vec::new();
    for k in 0..40 {
        let mut row = vec![k as f64 + 0.5, annuli[k][0].len() as f64];
        for v in annuli[k].iter_mut().chain(displayed[k].iter_mut()) {
            row.push(if v.len() >= 3 { median(v) } else { f64::NAN });
        }
        bins.push(row);
    }
    let cols = ["#087985", "#a55027", "#171717"];
    let labels = [
        "FAST OC",
        "FAST SC",
        "Voltage correction law, aligned at 20°",
    ];
    for ch in 0..3 {
        let anchor = bins[20][2];
        let pts = bins
            .iter()
            .filter_map(|r| {
                let v = if ch < 2 {
                    r[2 + ch]
                } else {
                    anchor + 10. * (scatter::law(r[0], &law) / scatter::law(20.5, &law)).log10()
                };
                v.is_finite().then_some([r[0], v])
            })
            .collect();
        p.push(Layer::Line(Line::new(pts, cols[ch])));
    }
    p.legend = Some(Legend::new(
        (0..3)
            .map(|i| LegendEntry::line(labels[i], cols[i]))
            .collect(),
    ));
    f.panels.push(p);
    f.save(&a[7])?;
    for r in &bins {
        println!(
            "{:4.1} {:5.0} {:7.2} {:7.2} {:7.2} {:7.2}",
            r[0], r[1], r[2], r[3], r[4], r[5]
        );
    }
    h.new_dataset::<f64>()
        .shape((bins.len(), 6))
        .create("angle_count_dwell_oc_sc_wide_oc_sc_db")?
        .write_raw(&bins.concat())?;
    save_vec(&h, "focusing_law_db", &law)?;
    text(&h,"method","October 18, 16 km equal-area blocks, pooled over dwells within the beam weight cut. Signed linear powers averaged before log. Repeated common terrain is counted per dwell. Missing bins lack direct support. Third plotted curve is the focusing power law normalized at 20.5 degrees.")?;
    Ok(())
}
