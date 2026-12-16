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
const L: f64 = 6.174522024694838;
const B: f64 = -0.08719146821471138;
fn main() -> hdf5::Result<()> {
    let f = hdf5::File::open("scan21-audit.h5")?;
    let out = hdf5::File::create("scan21-delivered.h5")?;
    let maps = [load("jro-pol-v20"), load("jro-pol-v21")];
    let mut ratios = vec![];
    let mut rejects = vec![];
    let mut total = 0;
    for name in f.member_names()? {
        let g = f.group(&name)?;
        total += 1;
        if !g.link_exists("accepted_model_steps_scale_concentration") {
            continue;
        }
        let pos = g.dataset("lon_lat_deg")?.read_raw::<f64>()?;
        let (sb, cb) = pos[1].to_radians().sin_cos();
        let [old, new] = maps.each_ref().map(|map| {
            (0..25921)
                .map(|i| {
                    let u = ((i % 161) as f64 - 80.) * 1.5 / R;
                    let y = ((i / 161) as f64 - 80.) * 1.5 / R;
                    let z = (1. - u * u - y * y).sqrt();
                    let lat = (y * cb + z * sb).asin();
                    let lon = pos[0].to_radians() + u.atan2(z * cb - y * sb);
                    let k = (((90. - lat.to_degrees()) * 32.) as usize).min(5759) * 11520
                        + (((180. + lon.to_degrees()).rem_euclid(360.) * 32.) as usize) % 11520;
                    if map[k] == 0 {
                        0.
                    } else {
                        10f32.powf(((map[k] as f32 - 1.) * 48. / 254. - 24.) / 10.)
                    }
                })
                .collect::<Vec<_>>()
        });
        let p = &new;
        let scale = 1.;
        let dl = pos[0].to_radians() - L;
        let de = -B.cos() * dl.sin();
        let dn = cb * B.sin() - sb * B.cos() * dl.cos();
        let length = de.hypot(dn).max(1e-10);
        let axis = (dn / length, -de / length);
        let mut cand: Vec<usize> = (0..25921)
            .filter(|&i| {
                (20..141).contains(&(i % 161))
                    && (20..141).contains(&(i / 161))
                    && old[i].is_finite()
                    && old[i] > 0.
            })
            .collect();
        cand.sort_unstable_by(|&i, &j| old[j].total_cmp(&old[i]));
        let mut peaks = Vec::<usize>::new();
        for i in cand {
            if peaks.iter().all(|&j| {
                ((i % 161) as f64 - (j % 161) as f64).hypot((i / 161) as f64 - (j / 161) as f64)
                    > 33.
            }) {
                peaks.push(i);
            }
            if peaks.len() == 7 {
                break;
            }
        }
        let profile = |p: &[f32], i: usize| {
            let mut bins = [0f64; 33];
            let mut samples = 0;
            for y in -19..=19 {
                for x in -19..=19 {
                    let a = x as f64 * axis.0 + y as f64 * axis.1;
                    let b = x as f64 * axis.1 - y as f64 * axis.0;
                    if b.abs() > 4. || a.abs() >= 16.5 {
                        continue;
                    }
                    let v = p[(i as i32 + 161 * y + x) as usize];
                    if v.is_finite() {
                        bins[(a.round() as i32 + 16) as usize] += v.max(0.) as f64;
                        samples += 1;
                    }
                }
            }
            let sum = bins.iter().sum::<f64>();
            let max = bins.iter().copied().fold(0., f64::max);
            let offset = bins
                .iter()
                .enumerate()
                .map(|(k, v)| (k as f64 - 16.) * v)
                .sum::<f64>()
                / sum;
            (sum / max, sum, offset, samples)
        };
        let baseprofiles: Vec<_> = peaks.iter().map(|&i| profile(&old, i)).collect();
        let mut widths = vec![];
        let mut energy = 0.;
        let mut retained = 0.;
        let mut drift = vec![];
        for (&peak, &(width, sum, center, count)) in peaks.iter().zip(&baseprofiles) {
            let (new_width, new_sum, new_center, new_count) = profile(p, peak);
            if count < 235 || new_count < 235 || !width.is_finite() || sum <= 0. {
                continue;
            }
            energy += sum;
            retained += (new_sum * scale).min(sum);
            if new_width.is_finite() {
                widths.push(new_width / width);
                drift.push((new_center - center).abs() * 1.5)
            }
        }
        widths.sort_by(f64::total_cmp);
        drift.sort_by(f64::total_cmp);
        let width = *widths.get(widths.len() / 2).unwrap_or(&f64::NAN);
        let shift = *drift.get(drift.len() / 2).unwrap_or(&f64::NAN);
        let retention = retained / energy;
        let coverage = p
            .iter()
            .zip(&old)
            .filter(|(a, b)| **a > 0. && b.is_finite())
            .count() as f64
            / old.iter().filter(|v| **v > 0.).count() as f64;
        let v = [pos[0], pos[1], width, shift, retention, coverage];
        out.new_dataset_builder()
            .with_data(&v)
            .create(name.as_str())?;
        if !(width < 0.995 && retention > 0.76 && coverage > 0.91 && shift < 4.5) {
            rejects.push(name.clone());
        }
        println!("{name} {width:.3} {shift:.2} {retention:.2} {coverage:.2}");
        ratios.push(width);
    }
    ratios.sort_by(f64::total_cmp);
    println!(
        "evaluated {total} accepted {} median width ratio {:?} flagged {}",
        ratios.len(),
        ratios.get(ratios.len() / 2),
        rejects.len()
    );
    if std::env::args().any(|s| s == "--exclude") {
        use std::io::Write;
        let mut file = std::fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open("scan21.exclude")
            .unwrap();
        for n in rejects {
            writeln!(file, "{n}").unwrap()
        }
    }
    Ok(())
}
const R: f64 = 1737.4;
