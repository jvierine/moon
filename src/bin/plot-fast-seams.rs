//! Distribution of the signed change across the same physical mosaic boundaries.
use anyhow::{ensure, Result};
use rustplotlib::*;
use std::collections::BTreeMap;
type Steps = BTreeMap<(i32, i32), [f64; 2]>;
fn read(path: &str) -> Result<Steps> {
    let h = hdf5::File::open(path)?;
    let rows = h
        .dataset("east_north_km_boundary_edges_oc_sc_step_db")?
        .read_raw::<f64>()?;
    Ok(rows
        .chunks_exact(5)
        .map(|r| ((r[0] as i32, r[1] as i32), [r[3], r[4]]))
        .collect())
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(args.len() == 4, "plot-fast-seams BEFORE AFTER FIGURE");
    let before = read(&args[1])?;
    let after = read(&args[2])?;
    let common: Vec<_> = before.keys().filter(|k| after.contains_key(*k)).collect();
    ensure!(common.len() > 20);
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 9.,
    });
    f.height_mm = 75.;
    for ch in 0..2 {
        let left = 23. + ch as f64 * 82.;
        let mut p = Panel::new(
            Rect::new(left, 8., 64., 50.),
            Axes::new(
                [0., 100.],
                [-15., 15.],
                "Boundary percentile",
                if ch == 0 { "Power step (dB)" } else { "" },
            ),
        );
        for (b, clr) in [(&before, "#994b25"), (&after, "#00727b")] {
            let mut v: Vec<_> = common.iter().map(|k| b[k][ch]).collect();
            v.sort_by(f64::total_cmp);
            let q = |pct: usize| v[((v.len() - 1) * pct + 50) / 100];
            let mut line = Line::new((5..=95).map(|i| [i as f64, q(i)]).collect(), clr);
            line.width_pt = 1.5;
            p.push(Layer::Line(line));
            println!(
                "{} {} blocks {} P10/median/P90 {:.2}/{:.2}/{:.2} dB",
                ["OC", "SC"][ch],
                v.len(),
                clr,
                q(10),
                q(50),
                q(90)
            );
        }
        if ch == 0 {
            p.legend = Some(Legend::new(vec![
                LegendEntry::line("Original join", "#994b25"),
                LegendEntry::line("Measured overlap", "#00727b"),
            ]));
        }
        f.panels.push(p);
        f.labels.push(Label::new(["OC", "SC"][ch], left + 32., 2.));
    }
    f.save(&args[3])?;
    Ok(())
}
