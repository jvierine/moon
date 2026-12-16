fn main() -> Result<(), Box<dyn std::error::Error>> {
    let f = hdf5::File::open("limbs.h5")?;
    let cand = hdf5::File::open(std::env::args().nth(1).unwrap())?;
    let cap = hdf5::File::open("capped.h5")?;
    for side in [-1., 1.] {
        let mut stats = vec![];
        for key in f.member_names()? {
            if !key.starts_with('W') {
                continue;
            }
            if hdf5::File::open("smooth-screen.h5")?.dataset(&format!("gentle/gain{key}"))?.read_raw::<f64>()?[1]<=0.{continue}
            let g = f.group(&key)?;
            let h = if cap.link_exists(&key) && !std::env::args().nth(1).unwrap().contains("only") {
                cap.group(&key)?
            } else {
                cand.group(&key)?
            };
            let center = g.dataset("center")?.read_raw::<f64>()?;
            let (x, y) = (center[0], center[1]);
            if side * x < 0. {
                continue;
            }
            let data = [g, h].map(|q| q.dataset("pol").unwrap().read_raw::<f32>().unwrap());
            let mut sums = [[0.; 3]; 2];
            let mut count = 0.;
            for i in 5..156 {
                for j in 5..156 {
                    let lat = y + (i - 80) as f64 * 0.0495;
                    let lon = x + (j - 80) as f64 * 0.0495 / lat.to_radians().cos();
                    if ((lat / 1.6).floor() as i32 + 2 * (lon / 1.6).floor() as i32).rem_euclid(5)
                        != 0
                    {
                        continue;
                    }
                    let mut u = [0.; 2];
                    for k in 0..2 {
                        for dy in -2..=2 {
                            for dx in -2..=2 {
                                let v = data[k][2 * ((i + dy) * 161 + j + dx) as usize] as f64;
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
            if count < 1000. || sums.iter().any(|v| v[0] < 0.5 * v[2]) {
                continue;
            }
            let q = sums.map(|v| v[1] * count / v[0].powi(2));
            stats.push(q[1] / q[0]);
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
