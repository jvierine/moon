fn blur(p: &[f32], w: usize, sx: f32, sy: f32, wrap: bool) -> Vec<f32> {
    let h = p.len() / w;
    let mut src = p.to_vec();
    for (axis, s) in [sx, sy].iter().enumerate() {
        let r = (3. * s).ceil() as isize;
        let kernel: Vec<_> = (-r..=r)
            .map(|d| (-0.5 * (d as f32 / s).powi(2)).exp())
            .collect();
        let mut dst = vec![0.; src.len()];
        for (i, v) in dst.iter_mut().enumerate() {
            let mut sum = 0.;
            let mut n = 0.;
            for (d, &a) in (-r..=r).zip(&kernel) {
                let j = if axis == 0 {
                    let x = (i % w) as isize + d;
                    if !wrap && !(0..w as isize).contains(&x) {
                        continue;
                    }
                    i - i % w + x.rem_euclid(w as isize) as usize
                } else {
                    let y = (i / w) as isize + d;
                    if !(0..h as isize).contains(&y) {
                        continue;
                    }
                    y as usize * w + i % w
                };
                let q = src[j];
                if q.is_finite() {
                    sum += a * q;
                    n += a
                }
            }
            *v = sum / n;
        }
        src = dst;
    }
    src
}
use rustfft::num_complex::Complex32 as C;
const K: usize = 255;
const W: usize = 161;
pub fn run(input: &str, output: &str) -> Result<(), Box<dyn std::error::Error>> {
    let f = hdf5::File::open(input)?;
    let out = hdf5::File::create(output)?;
    let weights = hdf5::File::open("tracked.h5")?
        .dataset("disk_power_ratio")?
        .read_raw::<f64>()?;
    for ref label in f.member_names()? {
        let name = label.as_str();
        if name == "utc" || name == "echo_interval" {
            continue;
        }
        let g = f.group(name)?;
        let data = g.dataset("sums")?.read_raw::<f32>()?;
        let geo = g.dataset("geometry")?.read_raw::<f64>()?;
        let pos = g.dataset("center")?.read_raw::<f64>()?;
        let grp = out.create_group(name)?;
        grp.new_dataset_builder().with_data(&pos).create("center")?;
        let mut a = Vec::new();
        let mut b = Vec::new();
        for q in data.chunks_exact(4) {
            a.push(C::new(q[0], q[1]));
            b.push(C::new(q[2], q[3]));
        }
        drop(data);
        let mut rot = vec![0f32; K];
        let mut results = vec![];
        let mut scores = vec![];
        let mut phases = vec![];
        let mut anchor = [0.; 3];
        for it in 0..=32 {
            let weight: Vec<_> = (0..K)
                .map(|j| {
                    let p = weights[j / 5] as f32;
                    ((p - 1.).max(0.) / p).sqrt()
                })
                .collect();
            let norm = 16. * weight.iter().map(|q| q * q).sum::<f32>();
            let z: Vec<_> = (0..K)
                .map(|j| C::from_polar(weight[j] / norm.sqrt(), rot[j]))
                .collect();
            let mut img = vec![];
            let mut jac = vec![];
            let mut mask = vec![];
            for i in 0..W * W {
                let h = geo[2 * i] as f32;
                let area = geo[2 * i + 1] as f32;
                let c = h.cos();
                let s = h.sin();
                let mut x = C::default();
                let mut y = C::default();
                for k in 0..K {
                    x += a[i * K + k] * z[k];
                    y += b[i * K + k] * z[k];
                }
                let aa = area * 0.25 / (1. + c * c);
                let ab = C::new(2. * aa * c, -0.5 * area / s);
                let value =
                    aa * (x.norm_sqr() + y.norm_sqr() - 0.03025748) + (ab * x * y.conj()).re;
                img.push(if s.abs() > 0.14 && x.norm_sqr() > 0. {
                    value
                } else {
                    f32::NAN
                });
                jac.push((
                    2. * aa * x.conj() + ab * y.conj(),
                    2. * aa * y.conj() + ab.conj() * x.conj(),
                ));
                let j = if name == "Tycho" { i / W } else { i % W };
                mask.push(match (j / 12) % 5 {
                    0 => 1,
                    2 => 2,
                    _ => 0,
                });
            }
            let sm = blur(&img, W, 1.25, 1.25, false);
            let mut m = [[0f64; 3]; 3];
            for i in 0..img.len() {
                if img[i].is_finite() && sm[i].is_finite() {
                    let v = sm[i].max(0.) as f64;
                    let q = &mut m[mask[i]];
                    q[0] += v;
                    q[1] += v * v;
                    q[2] += 1.;
                }
            }
            let score = m.map(|q| q[1] * q[2] / q[0].powi(2));
            if it == 0 {
                anchor = score;
            }
            if [0, 2, 4, 8, 16, 32].contains(&it) {
                let rel: [f64; 3] = std::array::from_fn(|k| score[k] / anchor[k]);
                println!("{name} {it} {rel:.4?}");
                scores.extend(rel);
                results.extend_from_slice(&img);
                phases.extend_from_slice(&rot);
            }
            if it == 32 {
                break;
            }
            let total: [f64; 2] = std::array::from_fn(|j| m.iter().map(|q| q[j]).sum());
            let mut totals = [[0f32; 2]; 9];
            for (i, v) in sm.iter().enumerate() {
                let k = (i % 161) / 54 + 3 * ((i / 161) / 54);
                let v = v.max(0.);
                totals[k][0] += v;
                totals[k][1] += v * v;
            }
            let mut deriv = vec![0.; W * W];
            for i in 0..img.len() {
                if sm[i] > 0. && img[i].is_finite() {
                    let total = totals[(i % 161) / 54 + 3 * ((i / 161) / 54)];
                    deriv[i] = 2. / 9. * (sm[i] / total[1] as f32 - 1. / total[0] as f32);
                }
            }
            let ds = blur(&deriv, W, 1.25, 1.25, false);
            let mut grad = vec![0f32; K];
            for (i, &q) in ds.iter().enumerate() {
                if q == 0. || !img[i].is_finite() {
                    continue;
                }
                let (gx, gy) = jac[i];
                for k in 0..K {
                    grad[k] -= q * ((gx * a[i * K + k] + gy * b[i * K + k]) * z[k]).im;
                }
            }
            let next: Vec<_> = (0..K)
                .map(|i| rot[i] * (0.985) + 0.45 * (grad[i] * K as f32).clamp(-1., 1.))
                .collect();
            rot = blur(&next, K, 0.95, 0.1, false);
            let mean = rot.iter().sum::<f32>() / K as f32;
            let slope = rot
                .iter()
                .enumerate()
                .map(|(j, v)| v * (j as f32 - 127.))
                .sum::<f32>()
                * 12.
                / ((K * K - 1) * K) as f32;
            for (i, q) in rot.iter_mut().enumerate() {
                *q -= mean + slope * (i as f32 - 127.);
            }
        }
        grp.new_dataset::<f32>()
            .shape([6, W, W])
            .create("pol")?
            .write_raw(&results)?;
        grp.new_dataset::<f32>()
            .shape([6, K])
            .create("phase")?
            .write_raw(&phases)?;
        grp.new_dataset::<f64>()
            .shape([6, 3])
            .create("scores")?
            .write_raw(&scores)?;
        out.flush()?;
    }
    Ok(())
}
