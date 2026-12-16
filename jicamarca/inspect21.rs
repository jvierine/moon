fn load(path: &str) -> Vec<u8> {
    let idx = std::fs::read_to_string(format!("{path}/index.json")).unwrap();
    let mut a = vec![0; 11520 * 5760];
    let data = std::fs::read(format!("{path}/level-5.pack")).unwrap_or_default();
    for (i, key) in idx
        .split("\"5\":[")
        .nth(1)
        .unwrap()
        .split(']')
        .next()
        .unwrap()
        .split(',')
        .enumerate()
    {
        let key = key.trim().trim_matches('"');
        let (x, y) = key.split_once('_').unwrap();
        let x = x.parse::<usize>().unwrap();
        let y = y.parse::<usize>().unwrap();
        let bytes = if data.is_empty() {
            std::fs::read(format!("{path}/5/{key}.bin")).unwrap()
        } else {
            data[i * 32400..][..32400].to_vec()
        };
        if bytes.len() != 32400 {
            println!("{path} {key} {}", bytes.len());
            continue;
        }
        for j in 0..180 {
            a[(180 * y + j) * 11520 + 180 * x..][..180].copy_from_slice(&bytes[180 * j..][..180]);
        }
    }
    a
}
use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 11.,
    });
    f.width_mm = 180.;
    f.height_mm = 302.;
    f.raster_dpi = 180.;
    let id = f.scale(Scale::new(
        [-8., 12.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let x: Vec<_> = (0..162).map(|i| (i as f64 - 80.5) * 1.5).collect();
    let maps = [load("jro-pol-v20"), load("jro-pol-v21")];
    let audit = hdf5::File::open("scan21-audit.h5")?;
    let mut rows = vec![];
    let mut all = 0;
    for n in audit.member_names()? {
        let g = audit.group(&n)?;
        all += 1;
        if !g.link_exists("accepted_model_steps_scale_concentration") {
            continue;
        }
        let pos = g.dataset("lon_lat_deg")?.read_raw::<f64>()?;
        let meta = g
            .dataset("accepted_model_steps_scale_concentration")?
            .read_raw::<f64>()?;
        rows.push((meta[3], n, pos[0], pos[1]));
    }
    rows.sort_by(|a, b| b.0.total_cmp(&a.0));
    println!(
        "{} of {} median {:.3}",
        rows.len(),
        all,
        rows[rows.len() / 2].0
    );
    let args: Vec<_> = std::env::args().skip(1).collect();
    for row in 0..4 {
        let (gain, n, l, b) = if args.len() == 4 {
            rows.iter().find(|a| a.1 == args[row]).unwrap().clone()
        } else {
            rows[row * rows.len() / 4].clone()
        };
        println!("{n} {l:.2} {b:.2} {gain:.3}");
        let name = format!("{:.1}°, {:.1}°", l, b);
        let (s, c) = b.to_radians().sin_cos();
        for k in 0..2 {
            let a: Vec<f64> = (0..25921)
                .map(|i| {
                    let u = ((i % 161) as f64 - 80.) * 1.5 / 1737.4;
                    let v = ((i / 161) as f64 - 80.) * 1.5 / 1737.4;
                    let z = (1. - u * u - v * v).sqrt();
                    let j = ((90. - (v * c + z * s).asin().to_degrees()) * 32.) as usize;
                    let i = ((180. + l + u.atan2(z * c - v * s).to_degrees()) * 32.) as usize;
                    (maps[k][j * 11520 + i] as f64 - 1.) * 48. / 254. - 24.
                })
                .collect();
            let mut ax = Axes::new(
                [-120., 120.],
                [-120., 120.],
                if row == 3 { "East (km)" } else { "" },
                format!("{name} · North (km)"),
            );
            ax.xticks = vec![-100., 0., 100.];
            ax.yticks = ax.xticks.clone();
            ax.show_y_axis = k == 0;
            let l = 21. + 67. * k as f64;
            let mut p = Panel::new(Rect::new(l, 12. + 70. * row as f64, 61., 61.), ax);
            p.pcolormesh(x.clone(), x.clone(), a, id)?;
            if row == 0 {
                p.labels
                    .push(Label::new(["Previous", "Refocused"][k], l + 30.5, 6.));
            }
            f.panels.push(p);
        }
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(151., 12., 3., 271.),
        id,
        "Pol (dB)",
        vec![-8., -4., 0., 4., 8., 12.],
    ));
    f.save("inspect21.png")?;
    f.save("inspect21.pdf")?;
    Ok(())
}
