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
        if bytes.len()!=32400 {println!("{path} {key} {}",bytes.len()); continue;}
        for j in 0..180 {
            a[(180 * y + j) * 11520 + 180 * x..][..180].copy_from_slice(&bytes[180 * j..][..180]);
        }
    }
    a
}
fn main() {
    let maps = [
        load(&std::env::args().nth(1).unwrap_or("jro-pol-v7".into())),
        load("../moon-fast-codex/local/fast-web/replay/full/site/fast-oc-v11"),
        load("lroc"),
    ];
    for (name, l, b) in SITES
        .into_iter()
        .chain([-88., -78., -68.].into_iter().flat_map(|l| {
            [-32., -17., -5., 20., 33.]
                .into_iter()
                .map(move |b| ("W", l, b))
        }))
    {
        let (s, c) = b.to_radians().sin_cos();
        let mut a = vec![[0f64; 3]; 201 * 201];
        for (i, p) in a.iter_mut().enumerate() {
            let x = (i % 201) as f64 - 100.;
            let y = (i / 201) as f64 - 100.;
            let z = (868.7f64.powi(2) - x * x - y * y).sqrt();
            let j = ((90. - ((y * c + z * s) / 868.7).asin().to_degrees()) * 32.) as usize * 11520
                + ((180. + l + x.atan2(z * c - y * s).to_degrees()) * 32.) as usize;
            for k in 0..3 {
                p[k] = maps[k][j] as f64;
            }
        }
        print!("{name} {l:.0} {b:.0}");
        for (k, m) in [(0, 1), (0, 2), (1, 2)] {
            let mut best = (-2., 0, 0);
            let mut zero = 0.;
            for dy in -16..=16 {
                for dx in -16..=16 {
                    let (mut n, mut u, mut v, mut uu, mut vv, mut uv) = (0., 0., 0., 0., 0., 0.);
                    for y in (30..171).step_by(2) {
                        for x in (30..171).step_by(2) {
                            let i = y * 201 + x;
                            let q = a[i][k];
                            let r = a[(i as i32 + dy * 201 + dx) as usize][m];
                            if q * r == 0. {
                                continue;
                            }
                            n += 1.;
                            u += q;
                            v += r;
                            uu += q * q;
                            vv += r * r;
                            uv += q * r;
                        }
                    }
                    let corr = (n * uv - u * v) / ((n * uu - u * u) * (n * vv - v * v)).sqrt();
                    if dx == 0 && dy == 0 {
                        zero = corr
                    }
                    if n > 1700. && corr > best.0 {
                        best = (corr, 2 * dx, 2 * dy);
                    }
                }
            }
            print!(" {zero:.2}->{:.2}({},{})", best.0, best.1, best.2);
        }
        println!();
    }
}
