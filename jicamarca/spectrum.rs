use rustfft::{num_complex::Complex32 as C, FftPlanner};
use std::f64::consts::{PI, TAU};
const R: f64 = 1737400.;
const G: usize = 1536;
const N: usize = 5600;
const D: f64 = 1498.96229;
const W: f64 = 299792458. / 49920000.;
const MID: usize = 2128;
const VX: f64 = -0.9896698728330626;
const VY: f64 = -0.14336506829276674;
const SIZE: usize = 161;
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
fn cis(p: f64) -> C {
    let (s, c) = p.sin_cos();
    C::new(c as f32, s as f32)
}
fn point(l: f64, b: f64) -> [f64; 3] {
    [l.cos() * b.cos(), l.sin() * b.cos(), b.sin()]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sinc(x: f64) -> f64 {
    if x.abs() < 1e-10 {
        1.
    } else {
        (PI * x).sin() / (PI * x)
    }
}
fn dem(d: &[u8], p: [f64; 3]) -> f64 {
    let x = p[1].atan2(p[0]).rem_euclid(TAU).to_degrees() * 64. - 0.5;
    let y = (90. - p[2].asin().to_degrees()) * 64. - 0.5;
    let mut sum = 0.;
    for i in 0..2 {
        for j in 0..2 {
            let k = 2
                * ((x.floor() as i32 + i).rem_euclid(23040) as usize
                    + 23040 * (y.floor() as i32 + j).clamp(0, 11519) as usize);
            sum += 0.5
                * i16::from_le_bytes([d[k], d[k + 1]]) as f64
                * (1. - (x - x.floor() - i as f64).abs())
                * (1. - (y - y.floor() - j as f64).abs());
        }
    }
    sum
}
fn interp(y: &[f64], x: f64) -> f64 {
    let u = x.clamp(0., y.len() as f64 - 1.);
    let j = u.floor() as usize;
    y[j] + (y[(j + 1).min(y.len() - 1)] - y[j]) * u.fract()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    const M: usize = 70;
    type Block = [C; M];
    fn fit(a: &[Block], weight: &[f32]) -> (Block, Vec<f64>) {
        let mut w: Block = std::array::from_fn(|j| C::new(weight[j], 0.));
        let mut score = vec![];
        for it in 0..=12 {
            let mut g = [C::default(); M];
            let mut s = [[0f64; 2]; 2];
            for (i, row) in a.iter().enumerate() {
                let hold = (i % SIZE / 16 + i / SIZE / 16) % 2;
                let u: C = row.iter().zip(w.iter()).map(|(a, b)| a * b).sum();
                let p = u.norm_sqr();
                s[hold][0] += p as f64;
                s[hold][1] += (p as f64).powi(2);
                if hold == 0 && it < 12 {
                    for j in 0..M {
                        g[j] += u * row[j].conj() * p
                    }
                }
            }
            if it == 0 || it == 12 {
                for q in s {
                    score.push(q[1] / q[0].powi(2));
                }
            }
            if it == 12 {
                break;
            }
            let scale = g.iter().map(|z| z.norm()).sum::<f32>() / 40.;
            let angle: Vec<_> = (0..M)
                .map(|j| (g[j] + C::new(0.18 * scale, 0.)).arg())
                .collect();
            let mut slope = 0.;
            let mut norm = 0.;
            for j in 0..M {
                let x = j as f32 - 24.;
                slope += weight[j] * angle[j] * x;
                norm += weight[j] * x * x;
            }
            for j in 0..M {
                w[j] = C::from_polar(weight[j], angle[j] - slope / norm * (j as f32 - 24.));
            }
        }
        (w, score)
    }
    let h = hdf5::File::open("tracked.h5")?;
    let a = hdf5::File::open("pass.h5")?;
    let rd = |f: &hdf5::File, k: &str| f.dataset(k).unwrap().read_raw::<f64>().unwrap();
    let l = rd(&h, "lon_deg");
    let b = rd(&h, "lat_deg");
    let r: Vec<_> = rd(&h, "r_km").iter().map(|v| v * 1000.).collect();
    let phase = rd(&h, "phase_rad");
    let utc = rd(&h, "utc");
    let dir: Vec<_> = (0..N)
        .map(|j| point(l[j].to_radians(), b[j].to_radians()))
        .collect();
    let ex = point(l[MID].to_radians() + PI / 2., 0.);
    let ey = point(l[MID].to_radians(), b[MID].to_radians() + PI / 2.);
    let prev = rd(&a, "cal/phase");
    let p = rd(&a, "auto/p");
    let q = rd(&a, "auto/q");
    let beta = rd(&a, "more/0.2_3");
    let res = rd(&a, "twelve/residual");
    let centers = rd(&a, "twelve/centers");
    let keep = a.dataset("twelve/keep")?.read_raw::<bool>()?;
    let gain = rd(&a, "secfit/gain");
    let sec = rd(&a, "secfit/phase");
    let threshold = rd(&h, "leading_power_ratio");
    let first = threshold.iter().position(|&v| v > 10.).unwrap() * 80;
    let end = (threshold.iter().rposition(|&v| v > 10.).unwrap() + 1) * 80;
    println!("echo {first}..{end} UTC {} {}", utc[first], utc[end - 1]);
    let mut v = vec![[C::default(); 2]; N * G * 2];
    let mut planner = FftPlanner::new();
    let fft = planner.plan_fft_forward(G);
    let ifft = planner.plan_fft_inverse(G * 2);
    let raw = h.dataset("pol")?.read_raw::<f32>()?;
    let mut row = vec![C::default(); 2 * G];
    for t in 0..N {
        for k in 0..2 {
            for j in 0..G {
                let m = ((k * N + t) * G + j) * 2;
                row[j] = C::new(raw[m], raw[m + 1])
            }
            fft.process(&mut row[..G]);
            row.copy_within(G / 2..G, 3 * G / 2);
            row[G / 2..3 * G / 2].fill(C::default());
            ifft.process(&mut row);
            for j in 0..2 * G {
                v[t * 2 * G + j][k] = row[j] / G as f32
            }
        }
    }
    let table: Vec<[f32; 16]> = (0..=4096)
        .map(|j| {
            let mut a = std::array::from_fn::<f32, 16, _>(|i| {
                let x = i as f64 - 7. - j as f64 / 4096.;
                (sinc(x) * (0.42 + 0.5 * (PI * x / 8.).cos() + 0.08 * (PI * x / 4.).cos())) as f32
            });
            let sum = a.iter().sum::<f32>();
            for x in &mut a {
                *x /= sum
            }
            a
        })
        .collect();
    let d = std::fs::read(
        std::env::var("HOME")? + "/src/moon-fast-codex/local/fast-web/psr/ldem_64.img",
    )?;
    let out = hdf5::File::create("spec.h5")?;
    out.new_dataset_builder().with_data(&utc).create("utc")?;
    out.new_dataset_builder()
        .with_data(&[first as u64, end as u64])
        .create("echo_interval")?;
    let offset = prev[1568] - phase[MID];
    let mut common = vec![0.; N];
    for t in 0..N {
        let j = t.clamp(560, 3695) - 560;
        common[t] = phase[j + 560] + offset - prev[j] - (p[j] + q[j]) / 2.;
    }
    const K: usize = 255;
    use rustplotlib::*;
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 185.,
        font_pt: 11.,
    });
    fig.width_mm = 185.;
    fig.height_mm = 168.;
    fig.raster_dpi = 180.;
    for (name, sign) in [("west", 1.), ("east", -1.)] {
        let mut rows = vec![];
        let mut prior = vec![0.; K];
        for i in 0..K {
            let t = 16 * i + 8;
            let j = (t as f64 - 567.5) / 16.;
            prior[i] = common[t]
                + interp(&beta[..196], j)
                + sign * 8. / 7. * (VX * interp(&beta[196..392], j) + VY * interp(&beta[392..], j));
        }
        for g in 830..1370 {
            let r0 = r[MID];
            let d0 = r0 - R + (g as f64 - 222.8) * D;
            let z = (r0 * r0 + R * R - d0 * d0) / (2. * r0 * R);
            let x = sign * (1. - z * z).sqrt();
            let loc: [f64; 3] =
                std::array::from_fn(|i| dir[MID][i] * z + x * (ex[i] * VX + ey[i] * VY));
            let mut a = vec![C::default(); K];
            for t in 0..K * 16 {
                let dr = (r[t] * r[t] + R * R - 2. * r[t] * R * dot(loc, dir[t])).sqrt()
                    - r[t]
                    - (d0 - r0);
                let pos = 2. * (g as f64 + dr / D);
                let j = pos as usize;
                let taps = &table[(pos.fract() * 4096.).round() as usize];
                let mut u = [C::default(); 2];
                for i in 0..16 {
                    for k in 0..2 {
                        u[k] += v[t * 2 * G + j - 7 + i][k] * taps[i];
                    }
                }
                a[t / 16] += (u[0] * cis(-(0.441 * x - 0.037)) + u[1]) * cis(2. * TAU * dr / W);
            }
            let norm = (a.iter().map(|z| z.norm_sqr()).sum::<f32>() / K as f32).sqrt();
            for q in &mut a {
                *q /= norm;
            }
            rows.push(a);
        }
        let mut mat = vec![vec![C::default(); K * K]; 2];
        for (g, a) in rows.iter().enumerate() {
            let m = &mut mat[(g / 12) % 2];
            for i in 0..K {
                for j in 0..K {
                    m[i * K + j] += a[i].conj() * a[j];
                }
            }
        }
        for m in &mut mat {
            for i in 0..K {
                for j in 0..K {
                    let lag = j as f64 - i as f64;
                    m[i * K + j] *= if i == j {
                        C::default()
                    } else {
                        cis(sign * lag.signum() * PI / 4.) / (lag.abs() as f32).sqrt()
                    };
                }
            }
        }
        let test = |w: &[C]| -> f32 {
            mat[1]
                .chunks(K)
                .enumerate()
                .map(|(i, row)| (w[i].conj() * row.iter().zip(w).map(|(a, b)| a * b).sum::<C>()).re)
                .sum::<f32>()
        };
        let base: Vec<_> = prior.iter().map(|q| cis(*q)).collect();
        let fitted = hdf5::File::open("fold.h5")?;
        let other = if sign > 0. { "east" } else { "west" };
        let sol = |s: &str| {
            rd(&fitted, &format!("{s}_1_255"))
                .into_iter()
                .map(cis)
                .collect::<Vec<_>>()
        };
        let mut ax = Axes::new(
            [-32., 32.],
            [-10., 16.],
            "Offset from predicted edge (mHz)",
            "Relative power (dB)",
        );
        ax.xticks = vec![-30., -20., -10., 0., 10., 20., 30.];
        ax.yticks = vec![-10., -5., 0., 5., 10., 15.];
        let mut panel = Panel::new(
            Rect::new(23., if sign > 0. { 17. } else { 93. }, 150., 57.),
            ax,
        );
        let fft = planner.plan_fft_forward(2048);
        for (label, w) in [
            ("Spatial prior", base.clone()),
            ("Opposite limb", sol(other)),
            ("Local fit", sol(name)),
        ] {
            let mut spec = vec![0.; 2048];
            for (g, a) in rows.iter().enumerate() {
                if (g / 12) % 2 == 0 {
                    continue;
                }
                let mut q = vec![C::default(); 2048];
                for i in 0..K {
                    q[i] = a[i] * w[i];
                }
                fft.process(&mut q);
                for (s, b) in spec.iter_mut().zip(q) {
                    *s += b.norm_sqr() as f64 / (264. * 255.);
                }
            }
            let points: Vec<_> = (-320..=320)
                .map(|i: i32| {
                    [
                        i as f64 * 1000. / (2048. * 4.992),
                        10. * spec[i.rem_euclid(2048) as usize].log10(),
                    ]
                })
                .collect();
            let peak = points.iter().max_by(|a, b| a[1].total_cmp(&b[1])).unwrap();
            println!("{name} {label} peak {peak:.3?}");
            panel.plot(points, label);
        }
        if sign > 0. {
            if let Some(l) = panel.legend.as_mut() {
                l.position = LegendPosition::OutsideAboveCenter;
            }
        } else {
            panel.legend = None;
        }
        panel.labels.push(Label::new(
            if sign > 0. { "West" } else { "East" },
            154.,
            if sign > 0. { 25. } else { 101. },
        ));
        fig.panels.push(panel);
        println!(
            "{name} prior {} plain {}",
            test(&base),
            test(&vec![cis(0.); K])
        );
        for (id, mut w) in [base, vec![cis(0.); K]].into_iter().enumerate() {
            for lag in [8, 32, 128, 255] {
                for _ in 0..30 {
                    for i in 0..K {
                        let q: C = (i.saturating_sub(lag)..(i + lag + 1).min(K))
                            .map(|j| mat[0][i * K + j] * w[j])
                            .sum();
                        w[i] = q / q.norm();
                    }
                }
                println!("{name} {id} {lag} {}", test(&w));
                let phase: Vec<_> = w.iter().map(|z| z.arg() as f64).collect();
                out.new_dataset_builder()
                    .with_data(&phase)
                    .create(format!("{name}_{id}_{lag}").as_str())?;
            }
        }
    }
    fig.save("edges.png")?;
    fig.save("edges.pdf")?;
    Ok(())
}
