use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let g = hdf5::File::open("pooled.h5")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 11.,
    });
    f.width_mm = 180.;
    f.height_mm = 108.;
    f.raster_dpi = 180.;
    for (r, (name, k)) in [("Orientale", 2), ("Tycho", 3)].into_iter().enumerate() {
        let a = g.dataset(&format!("{name}/phase"))?.read_raw::<f32>()?;
        let q = &a[k * 255..][..255];
        let pts: Vec<_> = (1..254)
            .map(|j| {
                [
                    (j as f64 + 0.5) * 4.992 / 60.,
                    -(q[j + 1] - q[j - 1]) as f64 / 9.984 * 299792458. * 49.92e6
                        / (4. * std::f64::consts::PI * 40.3e16)
                        * 1e6,
                ]
            })
            .collect();
        let max = pts.iter().map(|v| v[1].abs()).fold(0., f64::max);
        println!(
            "{name} peak {max} rms {}",
            (pts.iter().map(|v| v[1] * v[1]).sum::<f64>() / 253.).sqrt()
        );
        let mut ax = Axes::new(
            [0., 21.216],
            [-200., 200.],
            if r == 1 { "Elapsed time (min)" } else { "" },
            "µTECU/s",
        );
        ax.xticks = vec![0., 5., 10., 15., 20.];
        ax.yticks = vec![-200., 0., 200.];
        let y = 11. + r as f64 * 46.;
        let mut p = Panel::new(Rect::new(25., y, 149., 34.), ax);
        p.plot(pts, "");
        p.legend = None;
        p.labels.push(Label::new(
            format!("{name} · Equivalent residual dTEC/dt"),
            99.,
            y - 5.,
        ));
        f.panels.push(p);
    }
    f.save("rates.png")?;
    Ok(())
}
