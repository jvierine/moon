use anyhow::{ensure, Result};
use lunar_sar::*;
use num_complex::Complex64 as C;
use std::{
    fs::File,
    io::{Seek, SeekFrom},
    path::Path,
};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    match a.get(1).map(String::as_str) {
        Some("inventory") => {
            let r = inventory(Path::new(&a[2]))?;
            std::fs::write(&a[3], serde_json::to_vec_pretty(&r)?)?;
            println!("{} validated files", r.len());
        }
        Some("profile") => profile(Path::new(&a[2]), a[3].parse()?)?,
        _ => anyhow::bail!("inventory ROOT OUT.json | profile PRODUCT_DIR INDEX"),
    };
    Ok(())
}
fn profile(p: &Path, k: usize) -> Result<()> {
    ensure!(k < 128, "profile index");
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let start = inv
        .iter()
        .map(|e| e.first.utc)
        .fold(f64::INFINITY, f64::min);
    let end = inv
        .iter()
        .map(|e| e.last.utc)
        .fold(f64::NEG_INFINITY, f64::max);
    let target = start + (end - start) * k as f64 / 127.;
    let row = inv
        .iter()
        .min_by(|a, b| {
            let d = |e: &Entry| (e.first.utc - target).max(0.).max(target - e.last.utc);
            d(a).total_cmp(&d(b))
        })
        .unwrap();
    let g = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let gt = read_vec(&g, "utc_s")?;
    let gn = read_vec(&g, "near_delay_s")?;
    let gc = read_vec(&g, "center_delay_s")?;
    let mut f = File::open(&row.path)?;
    let off = locate(&mut f, target)?;
    f.seek(SeekFrom::Start(off))?;
    let nbin = 2501;
    let mut accum = vec![0.; nbin];
    let mut count = vec![0.; nbin];
    let mut raw = vec![0.; nbin];
    let mut folded_sum = vec![0.; 9301];
    let mut folded_count = vec![0.; 9301];
    let mut headers = vec![];
    let mut times = vec![];
    for _ in 0..32 {
        let Some((h, mut x)) = next_frame(&mut f)? else {
            break;
        };
        let tau = interp(&gt, &gn, h.utc);
        let fd = -h.freq * (interp(&gt, &gc, h.utc + 0.5) - interp(&gt, &gc, h.utc - 0.5));
        for (i, v) in x.iter_mut().enumerate() {
            *v *= C::from_polar(1., -2. * std::f64::consts::PI * fd * i as f64 / h.fs)
        }
        let order = (tau / (h.ipp_us * 1e-6)).floor();
        let nr = (h.pulse_us * 1e-6 * h.fs).round() as usize;
        ensure!(x.len() > nr, "receive gate shorter than pulse");
        let mut bins = vec![vec![]; nbin];
        for i in 0..=x.len() - nr {
            let delay = h.front_us * 1e-6 + i as f64 / h.fs + order * h.ipp_us * 1e-6;
            let b = ((delay - tau) * LIGHT / 2. + 0.5).floor() as i64 + 250;
            if b >= 0 && (b as usize) < nbin {
                bins[b as usize].push(i)
            }
        }
        {
            let r = reference(&h)?;
            let y = correlate(&x, &r);
            let mut sums = vec![0.; 9301];
            let mut nums = vec![0usize; 9301];
            for i in 0..=x.len() - nr {
                let range = (h.front_us * 1e-6 + i as f64 / h.fs) * LIGHT / 2.;
                let b = (range + 0.5).floor() as usize;
                if b < 9301 {
                    sums[b] += y[i].norm_sqr();
                    nums[b] += 1;
                }
            }
            for b in 0..9301 {
                if nums[b] > 0 {
                    folded_sum[b] += sums[b] / nums[b] as f64;
                    folded_count[b] += 1.;
                }
            }
            for b in 0..nbin {
                if !bins[b].is_empty() {
                    accum[b] += bins[b].iter().map(|i| y[*i].norm_sqr()).sum::<f64>()
                        / bins[b].len() as f64;
                    {
                        count[b] += 1.;
                        raw[b] += bins[b].iter().map(|i| x[*i].norm_sqr()).sum::<f64>()
                            / bins[b].len() as f64;
                    }
                }
            }
        }
        times.push(h.utc);
        headers.push(h);
    }
    ensure!(!times.is_empty(), "no pulses");
    for b in 0..nbin {
        {
            accum[b] = if count[b] > 0. {
                accum[b] / count[b]
            } else {
                f64::NAN
            };
        }
        raw[b] = if count[b] > 0. {
            raw[b] / count[b]
        } else {
            f64::NAN
        };
    }
    std::fs::create_dir_all(p.join("profiles-rust"))?;
    let out = hdf5::File::create(p.join(format!("profiles-rust/{k:03}.h5")))?;
    save_vec(
        &out,
        "range_from_predicted_leading_edge_km",
        &(0..nbin).map(|i| i as f64 - 250.).collect::<Vec<_>>(),
    )?;
    out.new_dataset::<f64>()
        .shape(nbin)
        .create("decoded_power")?
        .write_raw(&accum)?;
    save_vec(&out, "raw_power", &raw)?;
    save_vec(&out, "utc_s", &times)?;
    save_vec(&out, "retained_pulse_count", &count)?;
    save_vec(
        &out,
        "folded_range_km",
        &(0..9301).map(|i| i as f64).collect::<Vec<_>>(),
    )?;
    save_vec(
        &out,
        "folded_power",
        &(0..9301)
            .map(|i| {
                if folded_count[i] > 0. {
                    folded_sum[i] / folded_count[i]
                } else {
                    f64::NAN
                }
            })
            .collect::<Vec<_>>(),
    )?;
    text(&out, "headers", &serde_json::to_string(&headers)?)?;
    text(&out, "source", &row.path)?;
    text(&out, "implementation", include_str!("../lib.rs"))?;
    text(&out, "processing", include_str!("lunar.rs"))?;
    text(&out,"units","ADC units squared; unit-amplitude matched reference divided by sample count; 1 km power-bin average")?;
    text(
        &out,
        "waveform",
        "lfm_meteor matched_filter.py analytic downchirp; length and bandwidth from each raw header",
    )?;
    text(
        &out,
        "doppler_sign",
        "positive approaching; -carrier*d(two-way delay)/dt; mixed out before pulse compression",
    )?;
    println!(
        "{k} {} pulses {}",
        times.len(),
        stamp(times.iter().sum::<f64>() / times.len() as f64)
    );
    Ok(())
}
