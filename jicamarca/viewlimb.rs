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
    ("Tycho", -11.2153, -43.2958),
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
        width_mm: 248.,
        font_pt: 11.,
    });
    f.width_mm = 248.;
    f.height_mm = 190.;
    f.raster_dpi = 190.;
    let id = f.scale(Scale::new(
        [-8., 10.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    for (i, d) in ["jro-pol-v9", "jro-pol-v10"].iter().enumerate() {
        let a = load(d);
        let mut data = vec![];
        for j in (32 * 66..32 * 114).rev() {
            for x in 32 * 82..32 * 114 {
                let v = a[j * 11520 + x];
                data.push(if v == 0 {
                    -8.
                } else {
                    (v as f64 - 1.) * 48. / 254. - 24.
                });
            }
        }
        let mut ax = Axes::new([-98., -66.], [-24., 24.], "Longitude (°E)", "Latitude (°N)");
        ax.xticks = vec![-95., -85., -75., -65.];
        ax.yticks = vec![-20., -10., 0., 10., 20.];
        ax.show_y_axis = i == 0;
        let left = 19. + i as f64 * 113.;
        let mut p = Panel::new(Rect::new(left, 12., 107., 160.5), ax);
        p.pcolormesh(
            (0..=1024)
                .map(|i| -98. + i as f64 / 32.)
                .collect::<Vec<_>>(),
            (0..=1536)
                .map(|i| -24. + i as f64 / 32.)
                .collect::<Vec<_>>(),
            data,
            id,
        )?;
        p.labels.push(Label::new(
            ["Previous Pol", "Independent limb phase"][i],
            left + 53.5,
            6.,
        ));
        f.panels.push(p);
    }
    f.save("limb-test.png")?;
    f.save("limb-test.pdf")?;
    Ok(())
}
