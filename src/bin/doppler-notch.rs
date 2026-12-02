//! Remove long straight stripes of one orientation (opposite-hemisphere returns smeared along
//! Doppler) from every look, leaving all other structure untouched.
//!
//! doppler-notch PATCH_H5 OUT_H5 [--length-km L] [--width-km W] [--search-deg A] [--mean-only]
//! Per look, on dB power:
//!  1. Stripe orientation: the angle of the strongest line through the origin of the 2-D power
//!     spectrum (Hann-windowed, mean removed), relative to the ring-average power, searched
//!     within +-A degrees (default 25) of the look's Doppler axis. Stripes run perpendicular
//!     to that spectral line.
//!  2. Stripe pattern: running median along the stripe direction over L km (default 40),
//!     which keeps features that are long along the stripes and rejects compact ones such as
//!     craters, minus its running mean across the stripes over W km (default 12), so that only
//!     stripe-scale variation across the stripes remains.
//!  3. The pattern is subtracted in dB; unsupported cells stay NaN.
//! --mean-only writes just the mean of the filtered looks (linear power, cells supported in every
//! look) as one 32-bit plane, with looks_averaged, instead of every look.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;

fn bilinear(img: &[f64], n: usize, x: f64, y: f64) -> Option<f64> {
    if x < 0. || y < 0. || x > (n - 1) as f64 || y > (n - 1) as f64 {
        return None;
    }
    let (i, j) = ((x.floor() as usize).min(n - 2), (y.floor() as usize).min(n - 2));
    let (fx, fy) = (x - i as f64, y - j as f64);
    Some(img[j * n + i] * (1. - fx) * (1. - fy) + img[j * n + i + 1] * fx * (1. - fy) + img[(j + 1) * n + i] * (1. - fx) * fy + img[(j + 1) * n + i + 1] * fx * fy)
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mean_only = a.iter().any(|v| v == "--mean-only");
    a.retain(|v| v != "--mean-only");
    let mut opt = |flag: &str, default: f64| -> f64 {
        match a.iter().position(|v| v == flag) {
            Some(i) => {
                let v = a[i + 1].parse().unwrap();
                a.drain(i..i + 2);
                v
            }
            None => default,
        }
    };
    let length = opt("--length-km", 40.);
    let width = opt("--width-km", 12.);
    let search = opt("--search-deg", 25.);
    ensure!(a.len() == 3, "usage: doppler-notch PATCH_H5 OUT_H5 [--length-km L] [--width-km W] [--search-deg A]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let axis = read_vec(&h, "range_axis_east_north")?;
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    let freq = |i: usize| if i < n / 2 { i as f64 } else { i as f64 - n as f64 };
    let mut out = vec![f64::NAN; p.len()];
    let mut angles = Vec::new();
    for k in 0..looks {
        let img = &p[k * n * n..(k + 1) * n * n];
        let mut db: Vec<f64> = img.iter().map(|&v| if v.is_finite() && v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
        let mut fin: Vec<f64> = db.iter().copied().filter(|v| v.is_finite()).collect();
        fin.sort_by(f64::total_cmp);
        let med = fin[fin.len() / 2];
        db.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = med);

        // 1. Orientation from the power spectrum.
        let hann = |i: usize| 0.5 - 0.5 * (std::f64::consts::TAU * (i as f64 + 0.5) / n as f64).cos();
        let mut g: Vec<C> = (0..n * n).map(|q| C::new((db[q] - med) * hann(q % n) * hann(q / n), 0.)).collect();
        for row in g.chunks_exact_mut(n) {
            fft.process(row);
        }
        let mut col = vec![C::default(); n];
        for i in 0..n {
            for j in 0..n {
                col[j] = g[j * n + i];
            }
            fft.process(&mut col);
            for j in 0..n {
                g[j * n + i] = col[j];
            }
        }
        let pw: Vec<f64> = g.iter().map(|z| z.norm_sqr()).collect();
        let mut ring = vec![(0., 0usize); n];
        for j in 0..n {
            for i in 0..n {
                let r = freq(i).hypot(freq(j)).round() as usize;
                if r < n {
                    ring[r].0 += pw[j * n + i];
                    ring[r].1 += 1;
                }
            }
        }
        let ring: Vec<f64> = ring.iter().map(|(s, c)| if *c > 0 { s / *c as f64 } else { 1. }).collect();
        // Spectral line direction expected along the range axis (stripes along Doppler).
        let expect = axis[2 * k + 1].atan2(axis[2 * k]);
        let (mut best, mut best_score) = (expect, f64::MIN);
        let steps = (2. * search / 0.25) as i64;
        for st in 0..=steps {
            let th = expect + (st as f64 * 0.25 - search).to_radians();
            let (c, sn) = (th.cos(), th.sin());
            let mut score = 0.;
            let mut cnt = 0.;
            for r in 4..(n / 3) {
                for sign in [-1., 1.] {
                    let (x, y) = (sign * r as f64 * c, sign * r as f64 * sn);
                    let (i, j) = ((x.round() as i64).rem_euclid(n as i64) as usize, (y.round() as i64).rem_euclid(n as i64) as usize);
                    score += pw[j * n + i] / ring[r];
                    cnt += 1.;
                }
            }
            if score / cnt > best_score {
                best_score = score / cnt;
                best = th;
            }
        }
        // Stripes run perpendicular to the spectral line.
        let line = [best.cos(), best.sin()];
        let along = [-line[1], line[0]];
        angles.push(along[1].atan2(along[0]).to_degrees().rem_euclid(180.));

        // 2. Running median along the stripes.
        let half = (0.5 * length / cell).round() as i64;
        let mut dmed = vec![f64::NAN; n * n];
        let mut buf = Vec::with_capacity((2 * half + 1) as usize);
        for j in 0..n {
            for i in 0..n {
                buf.clear();
                for t in -half..=half {
                    if let Some(v) = bilinear(&db, n, i as f64 + t as f64 * along[0], j as f64 + t as f64 * along[1]) {
                        buf.push(v);
                    }
                }
                if buf.len() >= 5 {
                    let mid = buf.len() / 2;
                    buf.select_nth_unstable_by(mid, f64::total_cmp);
                    dmed[j * n + i] = buf[mid];
                }
            }
        }
        let filled: Vec<f64> = dmed.iter().map(|v| if v.is_finite() { *v } else { med }).collect();
        // Minus its running mean across the stripes.
        let hw = (0.5 * width / cell).round() as i64;
        let mut stripe = vec![0.; n * n];
        for j in 0..n {
            for i in 0..n {
                let (mut s, mut c) = (0., 0.);
                for t in -hw..=hw {
                    if let Some(v) = bilinear(&filled, n, i as f64 + t as f64 * line[0], j as f64 + t as f64 * line[1]) {
                        s += v;
                        c += 1.;
                    }
                }
                stripe[j * n + i] = filled[j * n + i] - s / c;
            }
        }
        // 3. Subtract.
        for q in 0..n * n {
            if img[q].is_finite() && img[q] > 0. {
                out[k * n * n + q] = 10f64.powf((db[q] - stripe[q]) / 10.);
            }
        }
    }
    println!("stripe orientation per look (deg from east): {}", angles.iter().map(|v| format!("{v:.1}")).collect::<Vec<_>>().join(" "));
    let o = hdf5::File::create(&a[2])?;
    if mean_only {
        let mean: Vec<f32> = (0..n * n)
            .map(|q| {
                let v: Vec<f64> = (0..looks).map(|k| out[k * n * n + q]).collect();
                if v.iter().all(|x| x.is_finite()) { (v.iter().sum::<f64>() / looks as f64) as f32 } else { f32::NAN }
            })
            .collect();
        o.new_dataset::<f32>().shape((1, n, n)).create("normalized_look_power")?.write_raw(&mean)?;
        save_vec(&o, "looks_averaged", &[looks as f64])?;
    } else {
        o.new_dataset::<f64>().shape((looks, n, n)).create("normalized_look_power")?.write_raw(&out)?;
    }
    for name in ["east_km", "north_km", "centre_lon_lat_deg", "utc_look_start_end_s", "range_axis_east_north", "doppler_rate_rad_per_km_s", "range_delay_s_per_km", "fold_phase_rms_rad_at_10km", "time_offset_s", "delay_bias_s"] {
        if let Ok(v) = read_vec(&h, name) {
            save_vec(&o, name, &v)?;
        }
    }
    for name in ["surface_model", "power_pooling"] {
        if let Ok(at) = h.attr(name) {
            text(&o, name, &at.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string())?;
        }
    }
    save_vec(&o, "doppler_notch_length_keep_km", &[length, width])?;
    save_vec(&o, "stripe_orientation_deg", &angles)?;
    text(&o, "filter", &format!("Destriped: per look, stripes of one measured orientation estimated by a {length} km running median along them minus a {width} km running mean across them, subtracted in dB."))?;
    Ok(())
}
