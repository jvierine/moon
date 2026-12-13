//! Plot the 90th percentile difference between pointings on held-out terrain.
use anyhow::{ensure, Result};
use rustplotlib::*;
use std::collections::BTreeMap;
fn q(v: &mut [f64], p: f64) -> f64 {
    v.sort_by(f64::total_cmp);
    v[((v.len() - 1) as f64 * p).round() as usize]
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(args.len() == 3, "plot-fast-gain-check HOLDOUT_H5 FIGURE");
    let h = hdf5::File::open(&args[1])?;
    let rows = h
        .dataset("east_north_dist_oc_sc_before_after")?
        .read_raw::<f64>()?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 215.,
        font_pt: 9.,
    });
    f.height_mm = 87.;
    let labels = ["OC", "SC", "OC/SC"];
    for ch in 0..3 {
        let left = 19. + ch as f64 * 65.;
        let mut p = Panel::new(
            Rect::new(left, 10., 54., 52.),
            Axes::new(
                [400., 1050.],
                [0., 8.],
                "Offset (km)",
                if ch == 0 {
                    "90th percentile |difference| (dB)"
                } else {
                    ""
                },
            ),
        );
        let cols = ["#9e4d23", "#006b77"];
        for (j, col) in cols.iter().enumerate() {
            let mut points = vec![];
            for lo in (350..1050).step_by(100) {
                let mut set = BTreeMap::<(i32, i32), Vec<f64>>::new();
                for r in rows.chunks_exact(7) {
                    if r[2] >= lo as f64 && r[2] < lo as f64 + 100. {
                        let a = r[3 + 2 * j];
                        let b = r[4 + 2 * j];
                        let e = [a, b, a - b][ch];
                        set.entry((r[0] as i32, r[1] as i32))
                            .or_default()
                            .push(e.abs());
                    }
                }
                if set.len() >= 20 {
                    let mut tiles = set.values_mut().map(|s| q(s, 0.5)).collect::<Vec<_>>();
                    points.push([lo as f64 + 50., q(&mut tiles, 0.9)]);
                }
            }
            let mut l = Line::new(points, *col);
            l.width_pt = 1.5;
            p.push(Layer::Line(l));
        }
        if ch == 0 {
            p.legend = Some(Legend::new(vec![
                LegendEntry::line("Reference fit", cols[0]),
                LegendEntry::line("Overlap correction", cols[1]),
            ]));
        }
        f.panels.push(p);
        f.labels.push(Label::new(labels[ch], left + 27., 4.));
    }
    f.save(&args[2])?;
    Ok(())
}
