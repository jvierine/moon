use rustfft::num_complex::Complex32 as C;
const K: usize = 255;
type Field = [f32; K];
struct Site {
    key: String,
    x: f64,
    y: f64,
    data: Vec<C>,
    split: Vec<usize>,
}
fn eval(s: &Site, phase: &Field, w: &Field) -> ([f64; 3], Field) {
    let z: [C; K] = std::array::from_fn(|j| C::from_polar(w[j], phase[j]));
    let mut moments = [[0f64; 2]; 3];
    let mut g = [0.; K];
    let mut h = [0.; K];
    for (v, &k) in s.data.chunks_exact(K).zip(&s.split) {
        let u: C = v.iter().zip(&z).map(|(a, b)| a * b).sum();
        let p = u.norm_sqr();
        moments[k][0] += p as f64;
        moments[k][1] += (p as f64).powi(2);
        if k == 0 {
            for j in 0..K {
                let d = -2. * (u.conj() * v[j] * z[j]).im;
                g[j] += d * p;
                h[j] += d;
            }
        }
    }
    let m = moments[0];
    let grad =
        std::array::from_fn(|j| 2. * (g[j] / (m[1] as f32 + 1e-20) - h[j] / (m[0] as f32 + 1e-20)));
    (
        moments.map(|q| {
            if q[0] > 0. {
                (q[1] / q[0].powi(2)).ln()
            } else {
                0.
            }
        }),
        grad,
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let f = hdf5::File::open("fineblocks.h5")?;
    let out = hdf5::File::create("cadence255.h5")?;
    let p = hdf5::File::open("tracked.h5")?
        .dataset("disk_power_ratio")?
        .read_raw::<f64>()?;
    let w: Field = std::array::from_fn(|j| ((p[j*51/K] - 1.).max(0.) / p[j*51/K]).sqrt() as f32);
    let mut sites = vec![];
    for key in f.member_names()? {
        if !key.starts_with('W') {
            continue;
        }
        let group = f.group(&key)?;
        let a = group.dataset("center")?.read_raw::<f64>()?;
        let (x, y) = (a[0], a[1]);
        let data = group
            .dataset("voltage")?
            .read_raw::<f32>()?
            .chunks(1020/K)
            .map(|v| v.chunks_exact(2).map(|q|C::new(q[0],q[1])).sum::<C>())
            .collect();
        let split = (0..1681)
            .map(|i| {
                let lat = y + (i / 41 - 20) as f64 * 0.198;
                let lon = x + (i % 41 - 20) as f64 * 0.198 / lat.to_radians().cos();
                match ((lat / 1.6).floor() as i32 + 2 * (lon / 1.6).floor() as i32).rem_euclid(5) {
                    0 => 1,
                    1 => 2,
                    _ => 0,
                }
            })
            .collect();
        sites.push(Site {
            key,
            x,
            y,
            data,
            split,
        });
    }
    let neighbors: Vec<Vec<usize>> = sites
        .iter()
        .map(|s| {
            sites
                .iter()
                .enumerate()
                .filter_map(|(j, q)| {
                    if (s.x - q.x).abs() + (s.y - q.y).abs() == 6. {
                        Some(j)
                    } else {
                        None
                    }
                })
                .collect()
        })
        .collect();
    let base: Vec<_> = sites.iter().map(|s| eval(s, &[0.; K], &w).0).collect();
    for (label, prior, temporal, spatial) in [
        ("gentle", 0.4, 0.3, 0.5),
        ("soft", 0.7, 0.35, 0.7),
        ("tight", 1.2, 0.5, 0.9),
    ] {
        let mut field = vec![[0f32; K]; sites.len()];
        for _ in 0..10 {
            let mut next = field.clone();
            for (i, s) in sites.iter().enumerate() {
                let a = &field[i];
                let (_, g) = eval(s, a, &w);
                let mut b: Field = std::array::from_fn(|j| {
                    let t = a[j.saturating_sub(1)] + a[(j + 1).min(K - 1)] - 2. * a[j];
                    let q = neighbors[i]
                        .iter()
                        .map(|&k| field[k][j] - a[j])
                        .sum::<f32>()
                        / (neighbors[i].len().max(1) as f32);
                    a[j] + 0.28
                        * ((g[j] * K as f32).clamp(-0.6, 0.6) + temporal * t + spatial * q
                            - prior * a[j])
                });
                let avg = b.iter().sum::<f32>() / K as f32;
                let ramp = b
                    .iter()
                    .enumerate()
                    .map(|(j, v)| v * (j as f32 - (K-1) as f32 * 0.5))
                    .sum::<f32>()
                    / ((K*K-1)*K) as f32 * 12.;
                for j in 0..K {
                    b[j] = (b[j] - avg - ramp * (j as f32 - (K-1) as f32 * 0.5)).clamp(-1.25, 1.25);
                }
                next[i] = b;
            }
            for i in 0..sites.len(){for j in 0..K{let c=next[i][j];let t=next[i][j.saturating_sub(1)]+next[i][(j+1).min(K-1)];let s=neighbors[i].iter().map(|&k|next[k][j]-c).sum::<f32>()/neighbors[i].len() as f32;field[i][j]=0.6*c+0.2*t+0.32*s;}}
        }
        let group = out.create_group(label)?;
        for side in [-1., 1.] {
            let mut stats = [0.; 3];
            let mut n = 0;
            let mut win = 0;
            for (i, s) in sites.iter().enumerate() {
                if s.x * side < 0. {
                    continue;
                }
                let val = eval(s, &field[i], &w).0;
                let d: [f64; 3] = std::array::from_fn(|k| val[k] - base[i][k]);
                group
                    .new_dataset_builder()
                    .with_data(&field[i])
                    .create(s.key.as_str())?;
                group
                    .new_dataset_builder()
                    .with_data(&d)
                    .create(format!("gain{}", s.key).as_str())?;
                if base[i].iter().all(|q| *q < 0.) {
                    n += 1;
                    for j in 0..3 {
                        stats[j] += d[j];
                    }
                    if d[2] > 0. {
                        win += 1;
                    }
                }
            }
            println!(
                "{label} {side} {win}/{n} {:.4?}",
                stats.map(|q| (q / n as f64).exp())
            );
        }
    }
    Ok(())
}
