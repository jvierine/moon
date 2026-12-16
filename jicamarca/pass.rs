use rustfft::{num_complex::Complex32 as C, FftPlanner};
use std::f64::consts::TAU;
const N: usize = 44800;
const G: usize = 1536;
const M: usize = N / 8;
const LAMBDA: f64 = 299792458. / 49.92e6;
const DR: f64 = 1498.96229;
fn cis(a: f64) -> C {
    C::from_polar(1., a as f32)
}
fn smooth(a: &[C], s: f32) -> Vec<C> {
    let n = (s * 3.).ceil() as usize;
    let w: Vec<f32> = (0..=n)
        .map(|j| (-0.5 * (j as f32 / s).powi(2)).exp())
        .collect();
    (0..a.len())
        .map(|i| {
            let mut v = C::default();
            let mut den = 0.;
            for j in i.saturating_sub(n)..(i + n + 1).min(a.len()) {
                let q = w[i.abs_diff(j)];
                v += q * a[j];
                den += q;
            }
            v / den
        })
        .collect()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("pass.h5")?;
    let d = h.dataset("volts")?;
    assert_eq!(d.shape(), [700, 4, 64, G, 2]);
    let data = d.read_raw::<f32>()?;
    let val = |t: usize, k: usize, r: usize| {
        let j = 2 * ((t / 64 * 256 + 64 * k + t % 64) * G + r);
        C::new(data[j], data[j + 1])
    };
    let mut q = [[C::default(); 2]; 700];
    let mut gain = [1f32; 700];
    for side in 0..2 {
        let mut a = vec![];
        let mut b = vec![];
        for i in 0..700 {
            let mut cross = C::default();
            let mut diff = 0.;
            for t in 64 * i..64 * i + 64 {
                for r in 222..235 {
                    let x = val(t, 2 * side, r);
                    let y = val(t, 2 * side + 1, r);
                    cross += x.conj() * y;
                    diff += x.norm_sqr() - y.norm_sqr();
                }
            }
            a.push(cross);
            b.push(C::new(diff, 0.));
        }
        for (i, (c, d)) in smooth(&a, 1.6).into_iter().zip(smooth(&b, 1.6)).enumerate() {
            q[i][side] = 2. * c / ((d.re * d.re + 4. * c.norm_sqr()).sqrt() + d.re).max(1e-10);
        }
    }
    let pol = |t: usize, k: usize, r: usize| {
        let a = q[t / 64][k];
        (val(t, k * 2, r) + a.conj() * val(t, k * 2 + 1, r)) / (1. + a.norm_sqr()).sqrt()
    };
    let mut g = vec![];
    let mut xc = vec![];
    for i in 0..700 {
        let mut e = C::default();
        let mut c = C::default();
        for t in 64 * i..64 * i + 64 {
            for r in 222..230 {
                let x = pol(t, 0, r);
                let y = pol(t, 1, r);
                c += x * y.conj();
                e += C::new(x.norm_sqr(), y.norm_sqr());
            }
        }
        xc.push(c);
        g.push(e);
    }
    let ang = smooth(&xc, 1.);
    for (i, a) in smooth(&g, 5.).into_iter().enumerate() {
        gain[i] = (a.re / a.im).sqrt();
    }
    let inter = |t: usize| {
        let j = (t as f32 / 64. - 0.5).clamp(0., 698.9999);
        let k = j as usize;
        let c = ang[k] * (1. - j.fract()) + ang[k + 1] * j.fract();
        c / c.norm() * gain[t / 64]
    };
    let mut corr = vec![C::default(); N];
    for t in 4..N - 4 {
        for r in 222..230 {
            let z = |u| pol(u, 0, r) + pol(u, 1, r) * inter(u);
            corr[t] += z(t + 4) * z(t - 4).conj();
        }
    }
    let mut sum = 0.;
    let phase: Vec<f64> = smooth(&corr, 22.)
        .iter()
        .map(|c| {
            sum += c.arg() as f64 / 8.;
            sum
        })
        .collect();
    let mut time = vec![];
    let mut phi = vec![];
    let mut dirs = vec![];
    for key in ["utc", "r_km", "lon_deg", "lat_deg"] {
        let a = h.dataset(key)?.read_raw::<f64>()?;
        let b: Vec<_> = a
            .chunks_exact(8)
            .map(|v| v.iter().sum::<f64>() / 8.)
            .collect();
        if key == "utc" {
            time = b
        } else {
            dirs.push(b)
        }
    }
    let mut v = vec![C::default(); 2 * M * G];
    for t in 0..N {
        let w = cis(-phase[t]) / 8.;
        let z = inter(t);
        if t % 8 == 0 {
            phi.push(phase[t..t + 8].iter().sum::<f64>() / 8.)
        }
        for r in 0..G {
            v[t / 8 * G + r] += pol(t, 0, r) * w;
            v[(M + t / 8) * G + r] += pol(t, 1, r) * w * z;
        }
    }
    drop(data);
    let mut power = vec![];
    let mut noise = vec![];
    for j in 0..70 {
        let mut p = [0.; 3];
        for k in 0..2 {
            for t in j * 80..(j + 1) * 80 {
                for (m, rg) in [222..235, 500..1200, 1440..1510].into_iter().enumerate() {
                    let l = rg.len();
                    for r in rg {
                        p[m] += v[(k * M + t) * G + r].norm_sqr() as f64 / (l * 160) as f64
                    }
                }
            }
        }
        println!(
            "{j} {:.1} {:.1} {:.2} {:.2}",
            (time[j * 80] - 1445472000.) / 60.,
            10. * (p[0] / p[2]).log10(),
            10. * (p[1] / p[2]).log10(),
            phi[j * 80]
        );
        power.push(p[0] / p[2]);
        noise.push(p[1] / p[2]);
    }
    let mut fft = FftPlanner::new();
    let forward = fft.plan_fft_forward(G);
    let inverse = fft.plan_fft_inverse(G);
    let mid = phi[2128];
    for (j, row) in v.chunks_exact_mut(G).enumerate() {
        let dg = (phi[j % M] - mid) * LAMBDA / (2. * TAU * DR);
        forward.process(row);
        for (k, a) in row.iter_mut().enumerate() {
            let freq = if k < G / 2 {
                k as f64
            } else {
                k as f64 - G as f64
            };
            *a *= cis(TAU * freq * dg / G as f64) / G as f32
        }
        inverse.process(row);
    }
    let out = hdf5::File::create("tracked.h5")?;
    for (key, a) in [
        ("utc", &time),
        ("phase_rad", &phi),
        ("r_km", &dirs[0]),
        ("lon_deg", &dirs[1]),
        ("lat_deg", &dirs[2]),
        ("leading_power_ratio", &power),
        ("disk_power_ratio", &noise),
    ] {
        out.new_dataset_builder().with_data(a).create(key)?;
    }
    let pairs: Vec<_> = v.iter().flat_map(|c| [c.re, c.im]).collect();
    out.new_dataset::<f32>()
        .shape([2, M, G, 2])
        .create("pol")?
        .write_raw(&pairs)?;
    Ok(())
}
