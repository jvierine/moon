fn main() -> Result<(), Box<dyn std::error::Error>> {
    let f = hdf5::File::open("limbs.h5")?;
    let cand = hdf5::File::open("only16.h5")?;
    let prev = hdf5::File::open("only.h5")?;
    let reg = hdf5::File::open("smooth-screen.h5")?;
    let out = hdf5::File::create("evaluation16.h5")?;
    for side in [-1., 1.] {
        let mut stats = vec![];
        for key in f.member_names()? {
            if !key.starts_with('W') {
                continue;
            }
            let ok = reg
                .dataset(&format!("gentle/gain{key}"))?
                .read_raw::<f64>()?[1]
                > 0.;
            let g = if ok {
                prev.group(&key)?
            } else {
                f.group(&key)?
            };
            let h = cand.group(&key)?;
            let center = g.dataset("center")?.read_raw::<f64>()?;
            let (x, y) = (center[0], center[1]);
            if side * x < 0. {
                continue;
            }
            let data = [g, h].map(|q| {
                let s = q.dataset("scores").unwrap().read_raw::<f64>().unwrap();
                let t = ((s[3] / s[1] - 1.) / 0.06).clamp(0., 1.);
                let w = (0.35 * t * t * (3. - 2. * t)) as f32;
                q.dataset("pol")
                    .unwrap()
                    .read_raw::<f32>()
                    .unwrap()
                    .chunks_exact(2)
                    .map(|v| {
                        if w > 0. {
                            v[0] + w * (v[1] - v[0])
                        } else {
                            v[0]
                        }
                    })
                    .collect::<Vec<_>>()
            });
            let mut gains = [1.; 2];
            for fold in 0..2 {
                let mut sums = [[0.; 3]; 2];
                let mut count = 0.;
                for i in 5..156 {
                    for j in 5..156 {
                        let lat = y + (i - 80) as f64 * 0.0495;
                        let lon = x + (j - 80) as f64 * 0.0495 / lat.to_radians().cos();
                        if ((lat / 1.6).floor() as i32 + 2 * (lon / 1.6).floor() as i32)
                            .rem_euclid(5)
                            != fold
                        {
                            continue;
                        }
                        let mut u = [0.; 2];
                        for k in 0..2 {
                            for dy in -2..=2 {
                                for dx in -2..=2 {
                                    let v = data[k][((i + dy) * 161 + j + dx) as usize] as f64;
                                    u[k] += v * (-0.5 * ((dx * dx + dy * dy) as f64)).exp();
                                }
                            }
                        }
                        if u.iter().any(|q| !q.is_finite()) {
                            continue;
                        }
                        count += 1.;
                        for k in 0..2 {
                            sums[k][0] += u[k];
                            sums[k][1] += u[k] * u[k];
                            sums[k][2] += u[k].abs();
                        }
                    }
                }
                if count < 850. || sums.iter().any(|v| v[0] < 0.5 * v[2]) {
                    continue;
                }
                let q = sums.map(|v| v[1] * count / v[0].powi(2));
                gains[fold as usize] = q[1] / q[0];
            }
            out.new_dataset_builder()
                .with_data(&gains)
                .create(key.as_str())?;
            if gains[0] > 1.005 {
                println!("{key} {:.4?}", gains);
                stats.push(gains[1]);
            }
        }
        stats.sort_by(f64::total_cmp);
        println!(
            "{side}: {} wins / {} median {:.4} geometric {:.4}",
            stats.iter().filter(|&&x| x > 1.).count(),
            stats.len(),
            stats[stats.len() / 2],
            (stats.iter().map(|q| q.ln()).sum::<f64>() / stats.len() as f64).exp()
        );
    }
    Ok(())
}
