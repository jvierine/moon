const SITES: [(&str, f64, f64); 12] = [
    ("Archimedes", -3.9931, 29.7172),
    ("Anaxagoras", -10.1712, 73.481),
    ("Carpenter", -51.2336, 69.5156),
    ("Copernicus", -20.0786, 9.6209),
    ("Moretus", -5.947, -70.6346),
    ("Philolaus", -32.8845, 72.2221),
    ("Plato", -9.3825, 51.6192),
    ("Pythagoras", -62.9759, 63.6814),
    ("Schomberger", 24.6912, -76.6392),
    ("North", -29.070654, 23.819291),
    ("Zucchius", -50.6484, -61.3822),
    ("Harpalus", -43.4938, 52.7316),
];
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
    f.height_mm = 160.;
    f.raster_dpi = 180.;
    let id = f.scale(Scale::new(
        [-8., 12.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let x: Vec<_> = (0..162).map(|i| (i as f64 - 80.5) * 1.5).collect();
    let maps = [load("../moon-fast-codex/local/fast-web/replay/full/site/fast-oc-v11"), load("jro-pol-v19")];
    for (row, (name, l, b)) in [
("East", -0.747494f64,-41.885444f64),
("Farther east",6.297945,-40.086951),
    ]
    .into_iter()
    .enumerate()
    {
        let (s, c) = b.to_radians().sin_cos();
        for k in 0..2 {
            let a: Vec<f64> = (0..25921)
                .map(|i| {
                    let u = ((i % 161) as f64 - 80.) * 1.5 / 1737.4;
                    let v = ((i / 161) as f64 - 80.) * 1.5 / 1737.4;
                    let z = (1. - u * u - v * v).sqrt();
                    let j = ((90. - (v * c + z * s).asin().to_degrees()) * 32.) as usize;
                    let i = ((180. + l + u.atan2(z * c - v * s).to_degrees()) * 32.) as usize;
                    if k==0 {(maps[k][j*11520+i] as f64-1.)*60./254.-58.+23.}else{(maps[k][j * 11520 + i] as f64 - 1.) * 48. / 254. - 24.}
                })
                .collect();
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
            p.pcolormesh(x.clone(), x.clone(), a, id)?;
            if row == 0 {
                p.labels
                    .push(Label::new(["FAST OC + 23 dB", "Jicamarca Pol"][k], l + 30.5, 6.));
            }
            f.panels.push(p);
        }
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(151., 12., 3., 131.),
        id,
        "Display (dB)",
        vec![-8., -4., 0., 4., 8., 12.],
    ));
    f.save("fastcheck.png")?;
    f.save("fastcheck.pdf")?;
    Ok(())
}
