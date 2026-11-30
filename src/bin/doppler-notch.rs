//! Suppress structure that is smooth along the Doppler direction, such as opposite-hemisphere
//! returns smeared along Doppler, with a 2-D Fourier notch applied to each look.
//!
//! doppler-notch PATCH_H5 OUT_H5 [--length-km L] [--keep-km K]
//! Each look's dB image (unsupported cells filled with the median) is mirror-padded to twice
//! its size and transformed. With d the cross-range (Doppler) axis of the look in the patch
//! plane and k_d the spatial frequency along it (cycles/km), the strip of components varying
//! more slowly than about L km along Doppler, w = exp(-(k_d L)^2 / 2) (1 - exp(-(|k| K)^2 / 2)),
//! is only reduced where its locally smoothed power P exceeds the surface power expected at
//! the same |k| (median over directions outside the strip): the gain is
//! 1 - w (1 - min(1, sqrt(P_expected / P))). Surface structure that happens to run along
//! Doppler, such as rims and shadows, keeps its expected power.
//! The filtered dB image is converted back to linear power; unsupported cells stay NaN.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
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
    let length = opt("--length-km", 20.);
    let keep = opt("--keep-km", 60.);
    ensure!(a.len() == 3, "usage: doppler-notch PATCH_H5 OUT_H5 [--length-km L] [--keep-km K]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let cell = east[1] - east[0];
    let axis = read_vec(&h, "range_axis_east_north")?;
    let m = 2 * n;
    let mut planner = FftPlanner::<f64>::new();
    let (f, fi) = (planner.plan_fft_forward(m), planner.plan_fft_inverse(m));
    let freq = |i: usize| (if i < m / 2 { i as f64 } else { i as f64 - m as f64 }) / (m as f64 * cell);
    let mut out = vec![f64::NAN; p.len()];
    for k in 0..looks {
        let img = &p[k * n * n..(k + 1) * n * n];
        let mut db: Vec<f64> = img.iter().map(|&v| if v.is_finite() && v > 0. { 10. * v.log10() } else { f64::NAN }).collect();
        let mut fin: Vec<f64> = db.iter().copied().filter(|v| v.is_finite()).collect();
        fin.sort_by(f64::total_cmp);
        let med = fin[fin.len() / 2];
        db.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = med);
        // Mirror padding to 2n x 2n.
        let mut g = vec![C::default(); m * m];
        for j in 0..m {
            let jj = if j < n { j } else { m - 1 - j };
            for i in 0..m {
                let ii = if i < n { i } else { m - 1 - i };
                g[j * m + i] = C::new(db[jj * n + ii], 0.);
            }
        }
        let mut col = vec![C::default(); m];
        let fft2 = |g: &mut Vec<C>, col: &mut Vec<C>, forward: bool| {
            let plan = if forward { &f } else { &fi };
            for row in g.chunks_exact_mut(m) {
                plan.process(row);
            }
            for i in 0..m {
                for j in 0..m {
                    col[j] = g[j * m + i];
                }
                plan.process(col);
                for j in 0..m {
                    g[j * m + i] = col[j];
                }
            }
        };
        fft2(&mut g, &mut col, true);
        // Doppler (cross-range) direction in east/north.
        let d = [-axis[2 * k + 1], axis[2 * k]];
        // Strip weight: 1 where the component is smooth along Doppler (and not the largest
        // scales), falling to 0 away from the strip.
        let weight = |i: usize, j: usize| {
            let (kx, ky) = (freq(i), freq(j));
            let kd = kx * d[0] + ky * d[1];
            (-(kd * length).powi(2) / 2.).exp() * (1. - (-(kx.hypot(ky) * keep).powi(2) / 2.).exp())
        };
        // Locally smoothed power spectrum (5 x 5 bins, periodic).
        let power: Vec<f64> = g.iter().map(|z| z.norm_sqr()).collect();
        let mut smooth = vec![0.; m * m];
        for j in 0..m {
            for i in 0..m {
                let mut s = 0.;
                for dj in -2i64..=2 {
                    for di in -2i64..=2 {
                        let jj = (j as i64 + dj).rem_euclid(m as i64) as usize;
                        let ii = (i as i64 + di).rem_euclid(m as i64) as usize;
                        s += power[jj * m + ii];
                    }
                }
                smooth[j * m + i] = s / 25.;
            }
        }
        // Expected (surface) power per radial frequency bin: median over directions outside
        // the strip.
        let dk = 1. / (m as f64 * cell);
        let nbins = m;
        let mut rings: Vec<Vec<f64>> = vec![Vec::new(); nbins];
        for j in 0..m {
            for i in 0..m {
                let (kx, ky) = (freq(i), freq(j));
                if (kx * d[0] + ky * d[1]).abs() * length > 2. {
                    let b = ((kx.hypot(ky) / dk).round() as usize).min(nbins - 1);
                    rings[b].push(smooth[j * m + i]);
                }
            }
        }
        let expected: Vec<f64> = rings
            .iter_mut()
            .map(|r| {
                if r.is_empty() {
                    f64::INFINITY
                } else {
                    r.sort_by(f64::total_cmp);
                    r[r.len() / 2]
                }
            })
            .collect();
        // Attenuate only the excess over the expected surface power inside the strip.
        for j in 0..m {
            for i in 0..m {
                let w = weight(i, j);
                if w < 1e-3 {
                    continue;
                }
                let (kx, ky) = (freq(i), freq(j));
                let b = ((kx.hypot(ky) / dk).round() as usize).min(nbins - 1);
                let ratio = (expected[b] / smooth[j * m + i].max(1e-300)).min(1.);
                g[j * m + i] *= 1. - w * (1. - ratio.sqrt());
            }
        }
        fft2(&mut g, &mut col, false);
        for j in 0..n {
            for i in 0..n {
                if img[j * n + i].is_finite() && img[j * n + i] > 0. {
                    out[k * n * n + j * n + i] = 10f64.powf(g[j * m + i].re / (m * m) as f64 / 10.);
                }
            }
        }
    }
    let o = hdf5::File::create(&a[2])?;
    o.new_dataset::<f64>().shape((looks, n, n)).create("normalized_look_power")?.write_raw(&out)?;
    for name in ["east_km", "north_km", "centre_lon_lat_deg", "utc_look_start_end_s", "range_axis_east_north", "doppler_rate_rad_per_km_s", "range_delay_s_per_km"] {
        if let Ok(v) = read_vec(&h, name) {
            save_vec(&o, name, &v)?;
        }
    }
    for name in ["surface_model", "power_pooling"] {
        if let Ok(at) = h.attr(name) {
            text(&o, name, &at.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string())?;
        }
    }
    save_vec(&o, "doppler_notch_length_keep_km", &[length, keep])?;
    text(&o, "filter", &format!("2-D Fourier notch on dB power: removes structure smoother than about {length} km along the look's Doppler (cross-range) axis, keeping scales above about {keep} km."))?;
    Ok(())
}
