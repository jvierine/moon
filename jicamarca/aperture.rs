use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("patch-pass.h5")?;
    let r = hdf5::File::open("tracked.h5")?;
    let t = h.dataset("utc")?.read_raw::<f64>()?;
    let phi = r.dataset("phase_rad")?.read_raw::<f64>()?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 245.,
        font_pt: 11.,
    });
    f.width_mm = 245.;
    f.height_mm = 216.;
    f.raster_dpi = 180.;
    let id = f.scale(Scale::new(
        [-8., 12.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let x: Vec<_> = (0..162).map(|i| (i as f64 - 80.5) * 1.5).collect();
    for (row, name) in ["Pythagoras", "Tycho"].iter().enumerate() {
        let a = h.dataset(&format!("{name}/pol"))?.read_raw::<f32>()?;
        let mut s: Vec<_> = a
            .chunks(3)
            .map(|q| q[0])
            .filter(|v| v.is_finite())
            .collect();
        s.sort_by(f32::total_cmp);
        let m = s[s.len() / 2].max(1e-6);
        for k in 0..3 {
            let mut ax = Axes::new(
                [-120., 120.],
                [-120., 120.],
                if row == 1 { "East (km)" } else { "" },
                format!("{name} · North (km)"),
            );
            ax.xticks = vec![-100., 0., 100.];
            ax.yticks = ax.xticks.clone();
            ax.show_y_axis = k == 0;
            let l = 21. + 67. * k as f64;
            let mut p = Panel::new(Rect::new(l, 12. + 70. * row as f64, 61., 61.), ax);
            p.pcolormesh(
                x.clone(),
                x.clone(),
                a.chunks(3)
                    .map(|v| 10. * ((v[k] / m) as f64).max(1e-6).log10())
                    .collect::<Vec<_>>(),
                id,
            )?;
            if row == 0 {
                p.labels.push(Label::new(
                    ["Central 978 s", "Echo interval 1,273 s", "All 1,747 s"][k],
                    l + 30.5,
                    6.,
                ));
            }
            f.panels.push(p);
        }
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(220., 12., 3., 131.),
        id,
        "Pol relative to central aperture median (dB)",
        vec![-8., -4., 0., 4., 8., 12.],
    ));
    let tec: Vec<_> = phi
        .iter()
        .map(|v| (v - phi[2128]) * 299792458. * 49.92e6 / (4. * std::f64::consts::PI * 40.3e16))
        .collect();
    println!(
        "TEC {:?}",
        tec.iter().take(4080).step_by(500).collect::<Vec<_>>()
    );
    let mut ax = Axes::new(
        [-3., 27.],
        [-1., 3.],
        "Minutes after 00:00 UTC on 22 October",
        "Relative TEC (TECU)",
    );
    ax.xticks = vec![0., 5., 10., 15., 20., 25.];
    ax.yticks = vec![-1., 0., 1., 2., 3.];
    let mut p = Panel::new(Rect::new(21., 168., 195., 33.), ax);
    p.plot(
        (0..4080)
            .map(|i| [(t[i] - 1445472000.) / 60., tec[i]])
            .collect::<Vec<_>>(),
        "",
    );
    p.legend = None;
    f.panels.push(p);
    f.save("aperture.png")?;
    f.save("aperture.pdf")?;
    Ok(())
}
