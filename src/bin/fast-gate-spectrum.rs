//! Inject a continuous band-limited point echo on measured gate histories.
//! Compare its recovered slow-time spectrum against a constant on the same pulses.
use anyhow::{ensure, Result};
use lunar_sar::{
    fast_time::{baseband_hz, reference_phase, window_start},
    interp, read_vec, save_vec, text,
};
use num_complex::Complex64 as C;
use rustfft::FftPlanner;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 4,
        "usage: fast-gate-spectrum SHARD PREDICTION QA_H5"
    );
    let h = hdf5::File::open(&a[1])?;
    let pred = hdf5::File::open(&a[2])?;
    let t = read_vec(&h, "utc_s")?;
    let gate = read_vec(&h, "gate_delay_s")?;
    let valid = h.dataset("valid")?.read_raw::<i8>()?;
    let pt = read_vec(&pred, "utc_s")?;
    let lead = read_vec(&pred, "leading_edge_delay_s")?;
    let out = hdf5::File::create_excl(&a[3])?;
    let fs = 375000.;
    let nw = 512;
    let mut planner = FftPlanner::new();
    let fft = planner.plan_fft_forward(nw);
    ensure!(
        t.len() == gate.len()
            && t.len() == valid.len()
            && t.len() > 100
            && t[0] >= pt[0]
            && t[t.len() - 1] <= pt[pt.len() - 1]
    );
    let mut s = vec![C::default(); nw];
    let mut z = vec![C::default(); t.len()];
    let mut nearest = z.clone();
    let mut frac = vec![0.; t.len()];
    let mut reference = z.clone();
    for (i, (&u, &g)) in t.iter().zip(&gate).enumerate() {
        let n = (interp(&pt, &lead, u) - g) * fs + 1400.;
        let start = window_start(n, nw);
        frac[i] = n - n.round();
        if valid[i] == 0 {
            continue;
        }
        reference[i] = C::new(1., 0.);
        // Ideal 300 kHz rectangular occupied band sampled at 375 kS/s.
        for (j, v) in s.iter_mut().enumerate() {
            let x = (start as f64 + j as f64 - n) * 0.8 * std::f64::consts::PI;
            *v = C::new(if x.abs() < 1e-12 { 1. } else { x.sin() / x }, 0.);
        }
        nearest[i] = s[nw / 2];
        fft.process(&mut s);
        z[i] = s
            .iter()
            .enumerate()
            .map(|(k, v)| {
                *v * C::from_polar(
                    1.,
                    reference_phase(baseband_hz(k, nw, fs), (start as f64 - n) / fs),
                )
            })
            .sum::<C>()
            / nw as f64;
    }
    let sample: Vec<_> = t
        .iter()
        .map(|u| ((u - t[0]) / 0.06).round() as usize)
        .collect();
    ensure!(
        sample.windows(2).all(|w| w[0] < w[1])
            && t.iter()
                .zip(&sample)
                .all(|(u, n)| (u - t[0] - *n as f64 * 0.06).abs() < 1e-4),
        "clock discontinuity"
    );
    let n = sample[sample.len() - 1] + 1;
    let fft = planner.plan_fft_forward(n);
    let mut cases = vec![("fourier", z.clone()), ("nearest", nearest)];
    for (key, name) in [
        ("oc_noise_power", "pulse_noise_oc"),
        ("sc_noise_power", "pulse_noise_sc"),
    ] {
        let noise = read_vec(&h, key)?;
        let mut nv = noise.clone();
        let med = *nv.select_nth_unstable_by(t.len() / 2, f64::total_cmp).1;
        cases.push((
            name,
            z.iter()
                .zip(noise)
                .map(|(v, p)| {
                    if p > 0. {
                        v * (med / p).sqrt()
                    } else {
                        C::default()
                    }
                })
                .collect(),
        ));
    }
    save_vec(&out, "utc_s", &t)?;
    save_vec(&out, "fractional_sample", &frac)?;
    save_vec(
        &out,
        "doppler_hz",
        &(0..n)
            .map(|k| baseband_hz(k, n, 1. / 0.06))
            .collect::<Vec<_>>(),
    )?;
    for (name, values) in cases {
        // Subtract the best constant response on the exact sample mask.
        let wsum: f64 = reference.iter().map(|v| v.re).sum();
        let mean = values.iter().sum::<C>() / wsum;
        let mut spectrum = vec![C::default(); n];
        for (i, k) in sample.iter().enumerate() {
            spectrum[*k] = values[i] - mean * reference[i];
        }
        fft.process(&mut spectrum);
        let p: Vec<_> = spectrum
            .iter()
            .map(|v| v.norm_sqr() / (wsum * mean.norm()).powi(2))
            .collect();
        let k = (1..n).max_by(|i, j| p[*i].total_cmp(&p[*j])).unwrap();
        println!(
            "{name}: strongest excess sideband {:.2} dBc at {:+.4} Hz; integrated {:.2} dBc",
            10. * p[k].log10(),
            baseband_hz(k, n, 1. / 0.06),
            10. * p.iter().sum::<f64>().log10()
        );
        save_vec(&out, &format!("{name}_relative_spectral_power"), &p)?;
    }
    text(&out,"description","Synthetic 300 kHz band-limited point measured on recorded FAST gate trajectory. Excess power relative to the coherent constant return, with sampling mask removed. The per-pulse noise-weighted cases are counterfactuals.")?;
    Ok(())
}
