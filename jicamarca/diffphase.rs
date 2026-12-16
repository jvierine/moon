use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 190.,
        font_pt: 11.,
    });
    f.width_mm = 190.;
    f.height_mm = 104.;
    f.raster_dpi = 180.;
    let mut ax = Axes::new(
        [-3., 19.],
        [-60., 60.],
        "Minutes after 00:00 UTC · 22 October 2015",
        "Phase rate (mHz)",
    );
    ax.xticks = vec![0., 3., 6., 9., 12., 15., 18.];
    ax.yticks = vec![-60., -30., 0., 30., 60.];
    let mut p = Panel::new(Rect::new(22., 16., 160., 70.), ax);
    for (n, label) in [("west", "West"), ("east", "East")] {
        let mut all = vec![];
        for fname in ["fold", "near", "far"] {
            let h = hdf5::File::open(format!("{fname}.h5"))?;
            let mut a = h.dataset(&format!("{n}_1_255"))?.read_raw::<f64>()?;
            for i in 1..a.len() {
                a[i] = a[i - 1] + (a[i] - a[i - 1]).sin().atan2((a[i] - a[i - 1]).cos());
            }
            let v: Vec<_> = a
                .windows(7)
                .map(|q| (q[6] - q[0]) * 1000. / (6. * 4.992 * std::f64::consts::TAU))
                .collect();
            println!(
                "{n} {fname} {:.2} {:.2}",
                v.iter().copied().fold(100., f64::min),
                v.iter().copied().fold(-100., f64::max)
            );
            all.push(v);
        }
        let mut diff: Vec<_> = (20..210).map(|i| (all[1][i] - all[2][i]).abs()).collect();
        diff.sort_by(f64::total_cmp);
        println!("{n} median rate disagreement {} mHz", diff[95]);
        p.plot(
            all[0]
                .iter()
                .enumerate()
                .map(|(i, &y)| [(-148.3635 + (i as f64 + 3.5) * 4.992) / 60., y])
                .collect::<Vec<_>>(),
            label,
        );
    }
    if let Some(l) = p.legend.as_mut() {
        l.position = LegendPosition::OutsideAboveCenter;
    }
    f.panels.push(p);
    f.save("rates.png")?;
    f.save("rates.pdf")?;
    Ok(())
}
