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
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let file = hdf5::File::open("diagonal.h5")?;
    let weights = hdf5::File::open("tracked.h5")?
        .dataset("disk_power_ratio")?
        .read_raw::<f64>()?;
    use rustplotlib::*;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 250.,
        font_pt: 11.,
    });
    f.width_mm = 250.;
    f.height_mm = 160.;
    f.raster_dpi = 250.;
    let id = f.scale(Scale::new(
        [-8., 15.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let x: Vec<_> = (0..162).map(|i| (i as f64 - 80.5) * 1.5).collect();
    for (row, name) in ["S1","S0"].into_iter().enumerate() {
        let g = file.group(name)?;
        let data = g.dataset("sums")?.read_raw::<f32>()?;
        let geo = g.dataset("geometry")?.read_raw::<f64>()?;
        let pos = g.dataset("center")?.read_raw::<f64>()?;
        let mut a = Vec::new();
        let mut b = Vec::new();
        for q in data.chunks_exact(4) {
            a.push(C::new(q[0], q[1]));
            b.push(C::new(q[2], q[3]));
        }
        drop(data);
        let rot=hdf5::File::open("balanced20.h5")?.group(name)?.dataset("phase")?.read_raw::<f32>()?[5*K..].to_vec();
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
        let mut images = [vec![], vec![], vec![]];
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
            let value = aa * (x.norm_sqr() + y.norm_sqr() - 0.03025748) + (ab * x * y.conj()).re;
            images[0].push(value);
            for (k, sign) in [(1, -1.), (2, 1.)] {
                images[k]
                    .push(area * (x - y * C::from_polar(1., sign * h)).norm_sqr() / (4. * s * s));
            }
        }
        let mut sorted = images[1].clone();
        sorted.sort_by(f32::total_cmp);
        let m = sorted[12960];
        println!("{name} {pos:?} {m}");
        for k in 0..3 {
            let sm = blur(&images[k], 161, 0.95, 0.95, false);
            if row == 0 {
                for (xc, yc) in [(84., -43.), (-74., 18.)] {
                    let mut q = [0f64; 2];
                    let mut n = [0.; 2];
                    for (i, v) in sm.iter().enumerate() {
                        let u = (i % 161) as f64 * 1.5 - 120. - xc;
                        let d = ((i / 161) as f64 * 1.5 - 120. - yc + 0.39 * u).abs();
                        if u.abs() > 22.5 {
                            continue;
                        }
                        let t = if d < 6. {
                            0
                        } else if d > 12. && d < 24. {
                            1
                        } else {
                            continue;
                        };
                        q[t] += *v as f64;
                        n[t] += 1.;
                    }
                    println!(
                        "{k} {xc} {:.4} {:.4} {:.2} dB",
                        q[0] / n[0],
                        q[1] / n[1],
                        10. * (q[0] * n[1] / q[1] / n[0]).log10()
                    );
                }
            }
            let a: Vec<_> = sm
                .iter()
                .map(|v| 10. * ((*v / m) as f64).max(1e-6).log10())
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
                p.labels.push(Label::new(
                    ["Power estimate", "Target retained", "Mirror retained"][k],
                    l + 30.5,
                    6.,
                ));
            }
            f.panels.push(p);
        }
    }
    f.colorbars.push(Colorbar::new(
        Rect::new(222., 12., 3., 131.),
        id,
        "Relative power (dB)",
        vec![-8., -4., 0., 4., 8., 12.],
    ));
    f.save("null20.png")?;
    f.save("null20.pdf")?;
    Ok(())
}
