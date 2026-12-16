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
    let out = hdf5::File::create("capped.h5")?;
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
    let fold = hdf5::File::open("fold.h5")?;
    for (name, lon, lat) in [
        -92f64, -86., -80., -74., -68., -62., 58., 64., 70., 76., 82.,
    ]
    .into_iter()
    .flat_map(|x| {
        (-7..=7).map(move |i| {
            let y = i as f64 * 6.;
            (format!("W{x}_{y}"), x, y)
        })
    })
    .chain([
        ("Hausen".to_string(), -88.9, -65.5),
        ("Pythagoras".to_string(), -62.9759, 63.6814),
    ]) {
        if lon<64. {continue}
        let center = point(lon.to_radians(), lat.to_radians());
        let east = point(lon.to_radians() + PI / 2., 0.);
        let north = point(lon.to_radians(), lat.to_radians() + PI / 2.);
        let cx = dot(center, ex);
        let cy = dot(center, ey);
        let cz = dot(center, dir[MID]);
        let mut coeff = [0.; 196];
        let mut weights = [0.; 12];
        for j in 0..12 {
            if keep[j] {
                let distance = (2.
                    - 2. * dot(
                        [cx, cy, cz],
                        [centers[3 * j], centers[3 * j + 1], centers[3 * j + 2]],
                    ))
                .max(0.)
                .sqrt()
                    * R
                    / 1000.;
                let u = ((165. - distance) / 60.).clamp(0., 1.);
                weights[j] = u * u * (3. - 2. * u);
            }
        }
        let norm = weights.iter().sum::<f64>().max(1.);
        let az = cy.atan2(cx).rem_euclid(TAU) * 48. / TAU;
        for j in 0..196 {
            coeff[j] = beta[j] + 8. / 7. * (cx * beta[196 + j] + cy * beta[392 + j]);
            for k in 0..12 {
                coeff[j] += weights[k] * res[k * 196 + j] / norm;
            }
            for m in 0..2 {
                let k = (az as usize + m) % 48;
                if gain[2 * k] > 1.018 && gain[2 * k + 1] > 0.995 {
                    coeff[j] += ((0.47 - cz) / 0.12).clamp(0., 1.)
                        * (1. - (az.fract() - m as f64).abs())
                        * sec[196 * k + j];
                }
            }
        }
        let mut solution = rd(&fold, if cx < 0. { "west_1_255" } else { "east_1_255" });
        for i in 1..solution.len() {
            solution[i] =
                solution[i - 1] + (solution[i] - solution[i - 1] + PI).rem_euclid(TAU) - PI;
        }
        let screen: Vec<_> = (0..N)
            .map(|t| interp(&solution, (t as f64 - 7.5) / 16.))
            .collect();
        let field = hdf5::File::open("smooth-screen.h5")?;
        let sq = hdf5::File::open("squint-model.h5")?;
        let dd = rd(
            &sq,
            if cx < 0. {
                "west_dynamic"
            } else {
                "east_dynamic"
            },
        );
        let zone = if cx < 0. { -92. } else { 58. };
        let nodes: Vec<_> = (0..9)
            .map(|i| {
                let x = (lon + 6. * ((i % 3) as f64 - 1.))
                    .clamp(zone, if cx < 0. { -62. } else { 82. });
                let y = (lat + 6. * ((i / 3) as f64 - 1.)).clamp(-42., 42.);
                if name.starts_with('W') {
                    rd(&field, &format!("gentle/W{x}_{y}"))
                } else {
                    vec![0.; 51]
                }
            })
            .collect();
        let along = cx * VX + cy * VY;
        let side = cy * VX - cx * VY;
        let delta = (15. - 12. * along - 3. * side) * 1000.;
        let rate = dot(dir[MID + 100], ex) * VX + dot(dir[MID + 100], ey) * VY;
        let ramp = 2. * TAU * delta * rate / (100. * W);
        let mut rows = vec![[[C::default(); M]; 2]; SIZE * SIZE];
        let geometry = |i: usize| {
            let dx = (i % SIZE) as f64 - 80.;
            let dy = (i / SIZE) as f64 - 80.;
            let scale = 1500. / R;
            let z0 = (1. - scale * scale * (dx * dx + dy * dy)).sqrt();
            let loc =
                std::array::from_fn(|k| center[k] * z0 + scale * (east[k] * dx + north[k] * dy));
            let h = R + dem(&d, loc);
            let x = dot(loc, ex);
            let y = dot(loc, ey);
            let z = dot(loc, dir[MID]);
            let rr = (1. + (h / r[MID]).powi(2) - 2. * h * z / r[MID]).sqrt();
            let half = (x * VY - y * VX)
                * ((TAU * 360.7 * R / (r[MID] * W)).powi(2) - 0.441f64.powi(2)).sqrt()
                / rr;
            (
                half,
                cis(-(0.441 * (x * VX + y * VY) / rr - 0.037)),
                (x * VY - y * VX).abs() / (rr * rr),
            )
        };
        let (half, _, _) = geometry(80 * 161 + 80);
        let rr = (1. + (R / r[MID]).powi(2) - 2. * R / r[MID] * cz).sqrt();
        let focus = |i: usize| {
            let dx = (i % SIZE) as f64 - 80.;
            let dy = (i / SIZE) as f64 - 80.;
            let scale = 1500. / R;
            let z0 = (1. - scale * scale * (dx * dx + dy * dy)).sqrt();
            let loc =
                std::array::from_fn(|k| center[k] * z0 + scale * (east[k] * dx + north[k] * dy));
            let h = R + dem(&d, loc);
            let x = dot(loc, ex);
            let y = dot(loc, ey);
            let z = dot(loc, dir[MID]);
            let rr = (1. + (h / r[MID]).powi(2) - 2. * h * z / r[MID]).sqrt();
            let half = (x * VY - y * VX)
                * ((TAU * 360.7 * R / (r[MID] * W)).powi(2) - 0.441f64.powi(2)).sqrt()
                / rr;
            if z < R / r[MID] || half.sin().abs() < 0.14 {
                return [[C::default(); M]; 2];
            }
            let mut sums = [[C::default(); M]; 2];
            let lon0 = loc[1].atan2(loc[0]).to_degrees();
            let lat0 = loc[2].asin().to_degrees();
            let u = (1. + (lon0 - lon) / 6.).clamp(0., 1.99999);
            let v0 = (1. + (lat0 - lat) / 6.).clamp(0., 1.99999);
            let idx = u as usize + 3 * v0 as usize;
            let gate =
                222.8 + ((r[MID] * r[MID] + h * h - 2. * r[MID] * h * z).sqrt() - r[MID] + R) / D;
            let bin = ((gate - 343.5) / 108.).clamp(0., 8.9999);
            let taper = (x * VX + y * VY).abs().min(1.);
            let mut aphase = C::default();
            let mut bphase = C::default();
            for t in 0..4080 {
                if t % 80 == 0 {
                    let j = t / 80;
                    let a = |k: usize| nodes[k][j] * (1. - u.fract()) + nodes[k + 1][j] * u.fract();
                    let extra = a(idx) * (1. - v0.fract()) + a(idx + 3) * v0.fract();
                    let b = |k: usize| interp(&dd[17 * k..17 * k + 17], ((j as f64 - 1.) / 3.).clamp(3.,12.)).clamp(-0.14,0.14);
                    let diff = 0.7
                        * taper
                        * (b(bin as usize) * (1. - bin.fract())
                            + b(bin as usize + 1) * bin.fract());
                    aphase = cis(extra - 0.5 * diff);
                    bphase = cis(extra + 0.5 * diff);
                }
                let u = dot(loc, dir[t]);
                if u < h / r[t] {
                    continue;
                }
                let dr = (r[t] * r[t] + h * h - 2. * r[t] * h * u).sqrt() - r[t] + R;
                let pos = 2. * (222. + 1200. / D + dr / D);
                let j = pos as usize;
                let taps = &table[(pos.fract() * 4096.).round() as usize];
                let mut a = C::default();
                let mut b = C::default();
                let sample = &v[(t * 2 * G + j - 7)..][..16];
                for k in 0..16 {
                    a += sample[k][0] * taps[k];
                    b += sample[k][1] * taps[k]
                }
                let ph = cis(2. * TAU * dr / W + screen[t]);
                a *= ph * aphase;
                b *= ph * bphase;
                sums[0][t / 80] += a;
                sums[1][t / 80] += b;
            }
            sums
        };
        std::thread::scope(|scope| {
            for (j, c) in rows.chunks_mut(2400).enumerate() {
                let func = &focus;
                scope.spawn(move || {
                    for (i, p) in c.iter_mut().enumerate() {
                        *p = func(2400 * j + i);
                    }
                });
            }
        });
        let mut weights: Vec<f32> = rd(&h, "disk_power_ratio")
            .iter()
            .map(|v| ((v - 1.).max(0.) / v).sqrt() as f32)
            .collect();
        weights[51..].fill(0.);
        let baseline: Block = std::array::from_fn(|j| C::new(weights[j], 0.));
        let alpha = cis(-(0.441 * along / rr - 0.037));
        let train: Vec<Block> = rows
            .iter()
            .map(|s| std::array::from_fn(|j| s[0][j] * alpha - s[1][j] * cis(-half)))
            .collect();
        let (best, score) = fit(&train, &weights);
        println!(
            "{name} gain {:.3} check {:.3}",
            score[2] / score[0],
            score[3] / score[1]
        );
        let mut pixels = vec![];
        for (i, s) in rows.iter().enumerate() {
            let (half, alpha, area) = geometry(i);
            for w in [&baseline, &best] {
                let [a, b] =
                    std::array::from_fn(|k| s[k].iter().zip(w).map(|(a, b)| a * b).sum::<C>());
                let en = weights.iter().map(|q| q * q).sum::<f32>() * 80.;
                let ab = a * b.conj() * alpha / en;
                let total = ((a.norm_sqr() + b.norm_sqr()) / en - 0.03025748) * 0.5;
                let c = half.cos() as f32;
                pixels.push(if half.sin().abs() < 0.14 || a.norm_sqr() == 0. {
                    f32::NAN
                } else {
                    0.5 * ((total + c * ab.re) / (1. + c * c) + ab.im / half.sin() as f32)
                        * area as f32
                });
            }
        }
        let g = out.create_group(&name)?;
        g.new_dataset::<f32>()
            .shape([SIZE, SIZE, 2])
            .create("pol")?
            .write_raw(&pixels)?;
        g.new_dataset_builder().with_data(&score).create("scores")?;
        g.new_dataset_builder()
            .with_data(&best.map(|z| z.arg()))
            .create("phase")?;
        g.new_dataset_builder()
            .with_data(&[lon, lat])
            .create("center")?;
        out.flush()?;
    }
    Ok(())
}
