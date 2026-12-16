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
fn main() {
    let a = load("jro-pol-v15");
    let b = load("jro-pol-v16");
    let r = load("../moon-fast-codex/local/fast-web/replay/full/site/fast-oc-v11");
    for (name, x0, x1) in [("West", -95, -59), ("East", 55, 85)] {
        let mut c = vec![];
        for x in (x0..x1).step_by(6) {
            for y in (-45..45).step_by(6) {
                let mut v = [0f64; 8];
                let mut change = 0.;
                for j in (84 - y) * 32..(90 - y) * 32 {
                    for i in (180 + x) * 32..(186 + x) * 32 {
                        let k = (j * 11520 + i) as usize;
                        let (u, w, t) = (a[k] as f64, b[k] as f64, r[k] as f64);
                        if u * w * t == 0. {
                            continue;
                        }
                        change += (u - w).abs();
                        for (q, p) in v.iter_mut().zip([1., u, w, t, u * u, w * w, t * t, u * t]) {
                            *q += p;
                        }
                    }
                }
                let n = v[0];
                if n < 8000. || change / n < 0.2 {
                    continue;
                }
                let mut cross = 0.;
                for j in (84 - y) * 32..(90 - y) * 32 {
                    for i in (180 + x) * 32..(186 + x) * 32 {
                        let k = (j * 11520 + i) as usize;
                        if a[k] > 0 {
                            cross += b[k] as f64 * r[k] as f64;
                        }
                    }
                }
                let corr = |i: usize, xy: f64| {
                    (n * xy - v[i] * v[3])
                        / ((n * v[i + 3] - v[i] * v[i]) * (n * v[6] - v[3] * v[3])).sqrt()
                };
                let (old, new) = (corr(1, v[7]), corr(2, cross));
                if old.is_finite() && new.is_finite() {
                    c.push((old, new));
                    println!(
                        "{} {} {:.4} {:.4} {:.3}",
                        x + 3,
                        y + 3,
                        old,
                        new,
                        change / n
                    )
                }
            }
        }
        println!(
            "{name} wins {} / {} averages {:.5} {:.5}",
            c.iter().filter(|(a, b)| b > a).count(),
            c.len(),
            c.iter().map(|p| p.0).sum::<f64>() / c.len() as f64,
            c.iter().map(|p| p.1).sum::<f64>() / c.len() as f64
        );
    }
}
