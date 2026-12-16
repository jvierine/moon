use std::{f64::consts::TAU, fs, io::Write};
const L: f64 = 6.174522024694838;
const B: f64 = -0.08719146821471138;
const R: f64 = 1737.4;
const VX: f64 = -0.9896698728330626;
const VY: f64 = -0.14336506829276674;
const Q: f64 = 1737.4 / 367175.;
fn rr(z: f64) -> f64 {
    (1. + Q * Q - 2. * z * Q).sqrt()
}
// d(range,f)/dA = (2*omega/lambda) * |Y| / rr^2. Common scale
// cancels in relative profiles. Unresolved fold excluded separately.
fn jac(x: f64, y: f64, z: f64) -> f64 {
    (x * VY - y * VX).abs() / rr(z).powi(2)
}
fn smooth(q: f64) -> f32 {
    let u = q.clamp(0., 1.);
    (u * u * (3. - 2. * u)) as f32
}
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
struct Grid {
    w: usize,
    p: Vec<Vec<f32>>,
}
impl Grid {
    fn load(h: &hdf5::File, name: &str, pitch: f32) -> Self {
        let ring = matches!(name, "limb" | "dense");
        let mut planes = vec![];
        let mut w = 0;
        for k in ["pol", "cross"] {
            let d = h.dataset(&format!("{name}/{k}")).unwrap();
            w = d.shape()[1];
            let a = d.read_raw::<f32>().unwrap();
            let mut bright = blur(
                &a,
                w,
                if ring {
                    if w == 9728 {
                        0.50
                    } else {
                        0.43
                    }
                } else {
                    1.65 / pitch
                },
                if ring { 0.62 } else { 1.65 / pitch },
                ring,
            );
            if ring {
                let mean = blur(&a, w, if w == 9728 { 1.7 } else { 0.91 }, 1.3, true);
                for (v, b) in bright.iter_mut().zip(mean) {
                    *v = b + (*v - b) * ((b - 0.015) / 0.035).clamp(0., 1.)
                }
            }
            let color = blur(
                &a,
                w,
                5. / pitch,
                if ring { 3.33 } else { 5. / pitch },
                ring,
            );
            planes.push(bright);
            planes.push(blur(&color, w, 0.849, 0.849, ring));
        }
        println!("loaded {name}");
        Self { w, p: planes }
    }
    fn get(&self, x: f64, y: f64) -> [f32; 4] {
        let w = self.w;
        let j = y.floor() as usize * w;
        let i = x.floor() as usize % w;
        let a = x.fract() as f32;
        let b = y.fract() as f32;
        let r = (i + 1) % w;
        std::array::from_fn(|k| {
            let p = &self.p[k];
            let lerp = |m| p[m + i] * (1. - a) + p[m + r] * a;
            lerp(j) * (1. - b) + lerp(j + w) * b
        })
    }
}
fn blend(a: &mut [f32; 4], b: [f32; 4], w: f32) {
    for k in 0..4 {
        if b[k].is_finite() {
            a[k] = if a[k].is_finite() {
                a[k] + (b[k] - a[k]) * w
            } else {
                b[k]
            }
        }
    }
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("globe7.h5")?;
    let disk = Grid::load(&h, "disk", 2.);
    let rim = Grid::load(&h, "limb", 2.24);
    let fine = Grid::load(&h, "dense", 1.12);
    let sites = [
        (-410., 434., Grid::load(&h, "Copernicus", 1.)),
        (-113., -1078., Grid::load(&h, "Tycho", 1.)),
        (-648., 1586., Grid::load(&h, "Pythagoras", 1.)),
    ];
    // Estimate area-corrected radial reference on annuli with equal azimuth weights.
    let mut law = [[0f64; 2]; 101];
    for j in 0..100 {
        let z = (j as f64 + 0.5) / 100.;
        let rho = (1. - z * z).sqrt();
        for k in 0..2 {
            let mut p = vec![];
            for n in 0..4096 {
                let t = TAU * n as f64 / 4096.;
                let (y, x) = (rho * t.sin(), rho * t.cos());
                let g = jac(x, y, z);
                if g * rr(z) < 0.09 {
                    continue;
                }
                let a = if z < 0.48 {
                    rim.get(n as f64 * 4864. / 4096., (z.asin() * R - 1.) / 1.5)
                } else {
                    disk.get(869. + x * R / 2., 869. + y * R / 2.)
                };
                if a[2 * k + 1].is_finite() {
                    p.push(a[2 * k + 1] as f64 * g)
                }
            }
            p.sort_by(f64::total_cmp);
            law[j][k] = p[p.len() / 2];
        }
    }
    for k in 0..2 {
        let old = law;
        for j in 0..100 {
            let mut s = 0.;
            let mut n = 0.;
            for a in 0..100 {
                if old[a][k] > 0. {
                    let w = (-0.5 * ((a as f64 - j as f64) / 1.7).powi(2)).exp();
                    s += w * old[a][k].ln();
                    n += w;
                }
            }
            law[j][k] = (s / n).exp();
        }
    }
    law[100] = law[99];
    println!("laws {:?} {:?}", law[0], law[99]);
    let dirs = ["jro-pol-v20", "jro-cross-v20", "jro-ratio-v20"];
    for d in dirs {
        fs::create_dir_all(d)?
    }
    let mut index = vec![];
    let mut w = 11520;
    let mut grid = vec![[0f32; 5]; w * w / 2];
    let mut diag = vec![Vec::new(); 4];
    for (row, line) in grid.chunks_mut(w).enumerate() {
        let (sl, cl) = (90. - (row as f64 + 0.5) / 32.).to_radians().sin_cos();
        for (col, a) in line.iter_mut().enumerate() {
            let (s, c) = (((col as f64 + 0.5) / 32. - 180.).to_radians() - L).sin_cos();
            let (x, y, z) = (
                cl * s,
                sl * B.cos() - cl * B.sin() * c,
                sl * B.sin() + cl * B.cos() * c,
            );
            // Empirical tie offsets in km along Doppler and line of sight.
            let along = x * VX + y * VY;
            let side = y * VX - x * VY;
            let taper = smooth((side.abs() - 0.09) / 0.19) as f64 * smooth((z - Q) / 0.045) as f64;
            let old = along - taper * (15.0 - 12.0 * along - 3.0 * side) / R;
            let z = z - taper * 1.2 / R;
            let side = side.signum() * (1. - old * old - z * z).max(0.).sqrt();
            let (x, y) = (old * VX - side * VY, old * VY + side * VX);
            let g = jac(x, y, z);
            if z <= Q || g * rr(z) < 0.09 {
                continue;
            }
            let mut p = [f32::NAN; 4];
            if z > 0.41 {
                p = disk.get(869. + x * R / 2., 869. + y * R / 2.);
                for (cx, cy, site) in &sites {
                    let u = x * R - cx;
                    let v = y * R - cy;
                    let r = u.hypot(v);
                    if r < 245. {
                        blend(
                            &mut p,
                            site.get(300. + u, 300. + v),
                            smooth((245. - r) / 60.),
                        )
                    }
                }
            }
            if z < 0.59 {
                let t = y.atan2(x).rem_euclid(TAU) / TAU;
                let rad = (z.asin() * R - 1.) / 1.5;
                blend(&mut p, rim.get(t * 4864., rad), smooth((0.59 - z) / 0.18));
                if z < 0.25 && y.abs() * R > 1400. {
                    blend(
                        &mut p,
                        fine.get(t * 9728., rad),
                        smooth((0.25 - z) / 0.045) * smooth((y.abs() * R - 1400.) / 90.),
                    )
                }
            }
            if !p.iter().all(|v| v.is_finite()) {
                continue;
            }
            let u = (100. * z - 0.5).max(7.5);
            let j = u as usize;
            if (0.23..0.26).contains(&z) && col % 5 == 0 {
                let i = if g < 0.18 {
                    0
                } else if g > 0.7 {
                    2
                } else {
                    4
                };
                if i < 4 {
                    diag[i].push(p[1]);
                    diag[i + 1].push(p[1] * g as f32);
                }
            }
            for k in 0..2 {
                let bg = law[j][k] * (1. - u.fract()) + law[j + 1][k] * u.fract();
                p[2 * k] *= (g / bg) as f32;
            }
            *a = [p[0], p[1], p[2], p[3], 1.];
        }
    }
    for v in &mut diag {
        v.sort_by(f32::total_cmp);
        println!("median {} {}", v.len(), v[v.len() / 2]);
    }
    let ph = hdf5::File::open("patch-fit.h5")?;
    let mut acc = vec![[0f32; 2]; w * w / 2];
    for name in ph.member_names()? {
        if name == "utc" || name == "echo_interval" {
            continue;
        }
        let h = ph.group(&name)?;
        let pos = h.dataset("center")?.read_raw::<f64>()?;
        let scores = h.dataset("scores")?.read_raw::<f64>()?;
        let quality = smooth((scores[3] / scores[1] - 1.) / 0.06);
        let a = h.dataset("pol")?.read_raw::<f32>()?;
        let raw: Vec<_> = a
            .chunks_exact(2)
            .map(|q| {
                if quality == 0. {
                    q[0]
                } else {
                    q[0] + quality * (q[1] - q[0])
                }
            })
            .collect();
        let bright = blur(&raw, 161, 0.95, 0.95, false);
        let p = Grid {
            w: 161,
            p: vec![bright; 4],
        };
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let mut points = vec![];
        let mut ratios = vec![];
        for j in 0..5760usize {
            let lat = 90. - (j as f64 + 0.5) / 32.;
            if (lat - pos[1]).abs() > 4.1 {
                continue;
            }
            let (s, c) = lat.to_radians().sin_cos();
            for i in 0..w {
                let lon = (i as f64 + 0.5) / 32. - 180.;
                let dl = (lon - pos[0]).to_radians();
                if dl.abs() > 0.6 {
                    continue;
                }
                let u = c * dl.sin() * R / 1.5;
                let v = (s * cb - c * sb * dl.cos()) * R / 1.5;
                let rad = u.hypot(v);
                if rad >= 79. {
                    continue;
                }
                let k = j * w + i;
                if grid[k][4] == 0. {
                    continue;
                }
                let z = s * B.sin() + c * B.cos() * (lon.to_radians() - L).cos();
                let a = (100. * z - 0.5).max(7.5);
                let bg = law[a as usize][0] * (1. - a.fract()) + law[a as usize + 1][0] * a.fract();
                let val = p.get(u + 80., v + 80.)[0] / bg as f32;
                if !val.is_finite() {
                    continue;
                }
                if val > 0. && grid[k][0] > 0. {
                    ratios.push(grid[k][0] / val)
                }
                points.push((k, val, smooth((79. - rad) / 24.)));
            }
        }
        if ratios.len() < 500 {
            continue;
        }
        ratios.sort_by(f32::total_cmp);
        let scale = ratios[ratios.len() / 2];
        println!("{name} scale {scale:.2} quality {quality:.2}");
        for (k, val, wt) in points {
            let wt = wt * (0.55 + 0.35 * quality);
            acc[k][0] += wt * val * scale;
            acc[k][1] += wt;
        }
    }
    for (a, [p, n]) in grid.iter_mut().zip(acc) {
        if n > 0. {
            a[0] += (p / n - a[0]) * n.min(0.95);
        }
    }
    let ph = hdf5::File::open("only.h5")?;
    let refmap = hdf5::File::open("limbs.h5")?;
    let reg = hdf5::File::open("smooth-screen.h5")?;
    let fast = hdf5::File::open("only16.h5")?;
    let eval = hdf5::File::open("evaluation16.h5")?;
    let mut acc = vec![[0f32; 2]; w * w / 2];
    for name in ph.member_names()? {
        if name == "utc" || name == "echo_interval" {
            continue;
        }
        let ok = name.starts_with("W")
            && reg
                .dataset(&format!("gentle/gain{name}"))?
                .read_raw::<f64>()?[1]
                > 0.;
        let h = if name.starts_with("W") && eval.dataset(&name)?.read_raw::<f64>()?[0] > 1.005 {
            fast.group(&name)?
        } else if ok {
            println!("screen {name}");
            ph.group(&name)?
        } else {
            refmap.group(&name)?
        };
        let pos = h.dataset("center")?.read_raw::<f64>()?;
        let scores = h.dataset("scores")?.read_raw::<f64>()?;
        let quality = 0.35 * smooth((scores[3] / scores[1] - 1.) / 0.06);
        let a = h.dataset("pol")?.read_raw::<f32>()?;
        let raw: Vec<_> = a
            .chunks_exact(2)
            .map(|q| {
                if quality == 0. {
                    q[0]
                } else {
                    q[0] + quality * (q[1] - q[0])
                }
            })
            .collect();
        let bright = blur(&raw, 161, 0.95, 0.95, false);
        let p = Grid {
            w: 161,
            p: vec![bright; 4],
        };
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let mut points = vec![];
        let mut ratios = vec![];
        for j in 0..5760usize {
            let lat = 90. - (j as f64 + 0.5) / 32.;
            if (lat - pos[1]).abs() > 4.1 {
                continue;
            }
            let (s, c) = lat.to_radians().sin_cos();
            for i in 0..w {
                let lon = (i as f64 + 0.5) / 32. - 180.;
                let dl = (lon - pos[0]).to_radians();
                if dl.abs() > 0.6 {
                    continue;
                }
                let u = c * dl.sin() * R / 1.5;
                let v = (s * cb - c * sb * dl.cos()) * R / 1.5;
                let rad = u.abs().max(v.abs());
                if rad >= 79. {
                    continue;
                }
                let k = j * w + i;
                if grid[k][4] == 0. {
                    continue;
                }
                let z = s * B.sin() + c * B.cos() * (lon.to_radians() - L).cos();
                let a = (100. * z - 0.5).max(7.5);
                let bg = law[a as usize][0] * (1. - a.fract()) + law[a as usize + 1][0] * a.fract();
                let val = p.get(u + 80., v + 80.)[0] / bg as f32;
                if !val.is_finite() {
                    continue;
                }
                if val > 0. && grid[k][0] > 0. {
                    ratios.push(grid[k][0] / val)
                }
                let edge = smooth((0.60 - z) / 0.16) * smooth((46. - lat.abs()) / 9.);
                points.push((k, val, edge * smooth((79. - rad) / 16.)));
            }
        }
        if ratios.len() < 500 {
            continue;
        }
        ratios.sort_by(f32::total_cmp);
        let scale = ratios[ratios.len() / 2].clamp(0.65, 1.45);
        println!("{name} scale {scale:.2} quality {quality:.2}");
        for (k, val, wt) in points {
            let wt = wt;
            acc[k][0] += wt * val * scale;
            acc[k][1] += wt;
        }
    }
    for (a, [p, n]) in grid.iter_mut().zip(acc) {
        if n > 0. {
            a[0] += (p / n - a[0]) * n.min(1.);
        }
    }
    let mut acc = vec![[0f32; 2]; w * w / 2];
    let ph = hdf5::File::open("sectorfit.h5")?;
    for ref label in ph.member_names()? {
        let name = label.as_str();
        let quality = 5usize;
        let h = ph.group(name)?;
        let pos = h.dataset("center")?.read_raw::<f64>()?;
        let a = h.dataset("pol")?.read_raw::<f32>()?;
        let raw = &a[quality * 25921..][..25921];
        let bright = blur(&raw, 161, 0.95, 0.95, false);
        let p = Grid {
            w: 161,
            p: vec![bright; 4],
        };
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let mut points = vec![];
        let mut ratios = vec![];
        for j in 0..5760usize {
            let lat = 90. - (j as f64 + 0.5) / 32.;
            if (lat - pos[1]).abs() > 4.1 {
                continue;
            }
            let (s, c) = lat.to_radians().sin_cos();
            for i in 0..w {
                let lon = (i as f64 + 0.5) / 32. - 180.;
                let dl = (lon - pos[0]).to_radians();
                if dl.abs() > 0.6 {
                    continue;
                }
                let u = c * dl.sin() * R / 1.5;
                let v = (s * cb - c * sb * dl.cos()) * R / 1.5;
                let rad = u.abs().max(v.abs());
                if rad >= 79. {
                    continue;
                }
                let k = j * w + i;
                if grid[k][4] == 0. {
                    continue;
                }
                let z = s * B.sin() + c * B.cos() * (lon.to_radians() - L).cos();
                let a = (100. * z - 0.5).max(7.5);
                let bg = law[a as usize][0] * (1. - a.fract()) + law[a as usize + 1][0] * a.fract();
                let val = p.get(u + 80., v + 80.)[0] / bg as f32;
                if !val.is_finite() {
                    continue;
                }
                if val > 0. && grid[k][0] > 0. {
                    ratios.push(grid[k][0] / val)
                }
                let edge = 1.;
                points.push((k, val, edge * smooth((79. - rad) / 19.)));
            }
        }
        if ratios.len() < 500 {
            continue;
        }
        ratios.sort_by(f32::total_cmp);
        let scale = ratios[ratios.len() / 2].clamp(0.65, 1.45);
        println!("{name} scale {scale:.2} quality {quality}");
        for (k, val, wt) in points {
            let wt = wt;
            acc[k][0] += wt * val * scale;
            acc[k][1] += wt;
        }
    }
    for (a, [p, n]) in grid.iter_mut().zip(acc) {
        if n > 0. {
            a[0] += (p / n - a[0]) * n.min(1.);
        }
    }
    let mut acc = vec![[0f32; 2]; w * w / 2];
    let ph = hdf5::File::open("smooth19.h5")?;
    for ref label in ph.member_names()? {
        let name = label.as_str();
        let flexible = hdf5::File::open("balanced19.h5")?;
        let read = |file: &hdf5::File, k: usize| -> hdf5::Result<Vec<f32>> {
            let a = file.group(name)?.dataset("pol")?.read_raw::<f32>()?;
            Ok(blur(&a[25921 * k..][..25921], 161, 0.95, 0.95, false))
        };
        let orig = read(&ph, 0)?;
        let sm = read(&ph, 5)?;
        let fl = read(&flexible, 5)?;
        let peak = |p: &[f32]| {
            (0..25921usize)
                .filter(|i| (14..147).contains(&(i % 161)) && (14..147).contains(&(i / 161)))
                .max_by(|&a, &b| p[a].total_cmp(&p[b]))
                .unwrap()
        };
        let i = peak(&sm);
        let j = peak(&fl);
        let delta =
            1.5 * ((i % 161) as f64 - (j % 161) as f64).hypot((i / 161) as f64 - (j / 161) as f64);
        let score = |p: &[f32]| {
            let mut q = [[0f64; 2]; 9];
            for (i, v) in p.iter().enumerate() {
                let k = (i % 161) / 54 + 3 * ((i / 161) / 54);
                let v = v.max(0.) as f64;
                q[k][0] += v;
                q[k][1] += v * v;
            }
            q.map(|[x, y]| y / x.powi(2))
        };
        let base = score(&orig);
        let gain = |p: &[f32]| {
            let mut a = score(p);
            for k in 0..9 {
                a[k] /= base[k]
            }
            a.sort_by(f64::total_cmp);
            a[4]
        };
        let use_fl = delta <= 4.5 && gain(&fl) > gain(&sm);
        println!(
            "check {name} shift {delta:.1} smooth {:.3} flexible {:.3} choose {use_fl} at {} {}",
            gain(&sm),
            gain(&fl),
            i % 161,
            i / 161
        );
        if (if use_fl { gain(&fl) } else { gain(&sm) }) < 1.045 || delta > 4.5 {
            continue;
        }
        let ph = if use_fl { &flexible } else { &ph };
        let quality = 5usize;
        let h = ph.group(name)?;
        let pos = h.dataset("center")?.read_raw::<f64>()?;
        let a = h.dataset("pol")?.read_raw::<f32>()?;
        let raw = &a[quality * 25921..][..25921];
        let bright = blur(&raw, 161, 0.95, 0.95, false);
        let p = Grid {
            w: 161,
            p: vec![bright; 4],
        };
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let mut points = vec![];
        let mut ratios = vec![];
        for j in 0..5760usize {
            let lat = 90. - (j as f64 + 0.5) / 32.;
            if (lat - pos[1]).abs() > 4.1 {
                continue;
            }
            let (s, c) = lat.to_radians().sin_cos();
            for i in 0..w {
                let lon = (i as f64 + 0.5) / 32. - 180.;
                let dl = (lon - pos[0]).to_radians();
                if dl.abs() > 0.6 {
                    continue;
                }
                let u = c * dl.sin() * R / 1.5;
                let v = (s * cb - c * sb * dl.cos()) * R / 1.5;
                let rad = u.abs().max(v.abs());
                if rad >= 79. {
                    continue;
                }
                let k = j * w + i;
                if grid[k][4] == 0. {
                    continue;
                }
                let z = s * B.sin() + c * B.cos() * (lon.to_radians() - L).cos();
                let a = (100. * z - 0.5).max(7.5);
                let bg = law[a as usize][0] * (1. - a.fract()) + law[a as usize + 1][0] * a.fract();
                let val = p.get(u + 80., v + 80.)[0] / bg as f32;
                if !val.is_finite() {
                    continue;
                }
                if val > 0. && grid[k][0] > 0. {
                    ratios.push(grid[k][0] / val)
                }
                let edge = 1.;
                points.push((k, val, edge * smooth((79. - rad) / 19.)));
            }
        }
        if ratios.len() < 500 {
            continue;
        }
        ratios.sort_by(f32::total_cmp);
        let scale = ratios[ratios.len() / 2].clamp(0.65, 1.45);
        println!("{name} scale {scale:.2} quality {quality}");
        for (k, val, wt) in points {
            let wt = wt;
            acc[k][0] += wt * val * scale;
            acc[k][1] += wt;
        }
    }
    for (a, [p, n]) in grid.iter_mut().zip(acc) {
        if n > 0. {
            a[0] += (p / n - a[0]) * n.min(1.);
        }
    }
    let mut acc = vec![[0f32; 2]; w * w / 2];
    let ph = hdf5::File::open("balanced20.h5")?;
    for ref label in ph.member_names()? {
        let name = label.as_str();
        let flexible = hdf5::File::open("flexible20.h5")?;
        let read = |file: &hdf5::File, k: usize| -> hdf5::Result<Vec<f32>> {
            let a = file.group(name)?.dataset("pol")?.read_raw::<f32>()?;
            Ok(blur(&a[25921 * k..][..25921], 161, 0.95, 0.95, false))
        };
        let orig = read(&ph, 0)?;
        let sm = read(&ph, 5)?;
        let fl = read(&flexible, 5)?;
        let peak = |p: &[f32]| {
            (0..25921usize)
                .filter(|i| (14..147).contains(&(i % 161)) && (14..147).contains(&(i / 161)))
                .max_by(|&a, &b| p[a].total_cmp(&p[b]))
                .unwrap()
        };
        let i = peak(&sm);
        let j = peak(&fl);
        let delta =
            1.5 * ((i % 161) as f64 - (j % 161) as f64).hypot((i / 161) as f64 - (j / 161) as f64);
        let score = |p: &[f32]| {
            let mut q = [[0f64; 2]; 9];
            for (i, v) in p.iter().enumerate() {
                let k = (i % 161) / 54 + 3 * ((i / 161) / 54);
                let v = v.max(0.) as f64;
                q[k][0] += v;
                q[k][1] += v * v;
            }
            q.map(|[x, y]| y / x.powi(2))
        };
        let base = score(&orig);
        let gain = |p: &[f32]| {
            let mut a = score(p);
            for k in 0..9 {
                a[k] /= base[k]
            }
            a.sort_by(f64::total_cmp);
            a[4]
        };
        let use_fl = delta <= 4.5 && gain(&fl) > gain(&sm);
        println!(
            "check {name} shift {delta:.1} smooth {:.3} flexible {:.3} choose {use_fl} at {} {}",
            gain(&sm),
            gain(&fl),
            i % 161,
            i / 161
        );
        if !matches!(name, "S0" | "S1" | "S3" | "S4") {
            continue;
        }
        let regular = hdf5::File::open("smooth20.h5")?;
        let (ph, quality) = if matches!(name, "S1" | "S0") {
            (&regular, 4usize)
        } else {
            (&ph, 5usize)
        };
        let h = ph.group(name)?;
        let pos = h.dataset("center")?.read_raw::<f64>()?;
        let a = h.dataset("pol")?.read_raw::<f32>()?;
        let raw = &a[quality * 25921..][..25921];
        let bright = blur(&raw, 161, 0.95, 0.95, false);
        let p = Grid {
            w: 161,
            p: vec![bright; 4],
        };
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let mut points = vec![];
        let mut ratios = vec![];
        for j in 0..5760usize {
            let lat = 90. - (j as f64 + 0.5) / 32.;
            if (lat - pos[1]).abs() > 4.1 {
                continue;
            }
            let (s, c) = lat.to_radians().sin_cos();
            for i in 0..w {
                let lon = (i as f64 + 0.5) / 32. - 180.;
                let dl = (lon - pos[0]).to_radians();
                if dl.abs() > 0.6 {
                    continue;
                }
                let u = c * dl.sin() * R / 1.5;
                let v = (s * cb - c * sb * dl.cos()) * R / 1.5;
                let rad = u.abs().max(v.abs());
                if rad >= 79. {
                    continue;
                }
                let k = j * w + i;
                if grid[k][4] == 0. {
                    continue;
                }
                let z = s * B.sin() + c * B.cos() * (lon.to_radians() - L).cos();
                let a = (100. * z - 0.5).max(7.5);
                let bg = law[a as usize][0] * (1. - a.fract()) + law[a as usize + 1][0] * a.fract();
                let val = p.get(u + 80., v + 80.)[0] / bg as f32;
                if !val.is_finite() {
                    continue;
                }
                if val > 0. && grid[k][0] > 0. {
                    ratios.push(grid[k][0] / val)
                }
                let edge = 1.;
                points.push((k, val, edge * smooth((79. - rad) / 19.)));
            }
        }
        if ratios.len() < 500 {
            continue;
        }
        ratios.sort_by(f32::total_cmp);
        let scale = ratios[ratios.len() / 2].clamp(0.65, 1.45);
        println!("{name} scale {scale:.2} quality {quality}");
        for (k, val, wt) in points {
            let wt = wt;
            acc[k][0] += wt * val * scale;
            acc[k][1] += wt;
        }
    }
    for (a, [p, n]) in grid.iter_mut().zip(acc) {
        if n > 0. {
            a[0] += (p / n - a[0]) * n.min(1.);
        }
    }
    for lev in (0..6).rev() {
        let mut files: Vec<_> = dirs
            .iter()
            .map(|d| {
                std::io::BufWriter::new(fs::File::create(format!("{d}/level-{lev}.pack")).unwrap())
            })
            .collect();
        let mut keys = vec![];
        for y in 0..w / 360 {
            for x in 0..w / 180 {
                let mut tiles = [[0u8; 32400]; 3];
                let mut any = false;
                for (i, a) in (0..180)
                    .flat_map(|dy| {
                        let m = (180 * y + dy) * w + 180 * x;
                        &grid[m..m + 180]
                    })
                    .enumerate()
                {
                    if a[4] <= 0. {
                        continue;
                    }
                    any = true;
                    for (k, (num, den, lo, hi)) in [
                        (a[0], a[4], -24., 24.),
                        (a[2], a[4], -24., 24.),
                        (a[1], a[3], -16., 22.),
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        if num > 0. && den > 0. {
                            tiles[k][i] = 1
                                + (254.
                                    * ((10. * (num / den).log10() - lo) / (hi - lo)).clamp(0., 1.))
                                .round() as u8
                        }
                    }
                }
                if any {
                    keys.push(format!("{x}_{y}"));
                    for k in 0..3 {
                        files[k].write_all(&tiles[k])?
                    }
                }
            }
        }
        println!("{lev} {}", keys.len());
        index.push(format!("\"{lev}\":{keys:?}"));
        for y in 0..w / 4 {
            for x in 0..w / 2 {
                let j = 2 * y * w + 2 * x;
                grid[y * w / 2 + x] = std::array::from_fn(|k| {
                    grid[j][k] + grid[j + 1][k] + grid[j + w][k] + grid[j + w + 1][k]
                });
            }
        }
        w /= 2;
        grid.truncate(w * w / 2);
    }
    for d in dirs {
        fs::write(
            format!("{d}/index.json"),
            format!("{{{}}}", index.join(",")),
        )?;
        fs::copy(
            format!("{}/meta.json", d.replace("v20", "v5")),
            format!("{d}/meta.json"),
        )?;
    }
    Ok(())
}
