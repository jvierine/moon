//! Independent near-specular scattering measurement from the Doppler-integrated FAST range spectra.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, text, LIGHT};
use rustplotlib::*;
use std::path::Path;
#[path = "fast_support/gain.rs"]
mod gain;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
#[allow(dead_code)]
#[path = "patch_support/frame.rs"]
mod frame;
fn unit(v: V) -> V {
    let norm = dot(v, v).sqrt();
    v.map(|x| x / norm)
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 8,
        "fast-delay-profile DATA_ROOT GAIN OVERLAP WINDOWS OUT_HDF5 OUT_PNG DWELL_DELAY_BIASES"
    );
    let base = Path::new(&a[1]);
    let g = gain::Gain::open(&a[2], &a[3])?;
    let st = hdf5::File::open(base.join("root-20221018/sector-states.h5"))?;
    let epoch = read_vec(&st, "epoch_utc_s")?[0];
    let geo = views(&st)?;
    let windows: Vec<[f64; 2]> = std::fs::read_to_string(&a[4])?
        .lines()
        .filter(|s| !s.trim().is_empty())
        .map(|s| {
            let w: Vec<_> = s.split_whitespace().collect();
            [w[1].parse().unwrap(), w[2].parse().unwrap()]
        })
        .collect();
    let mut law = read_vec(
        &hdf5::File::open(base.join("root-20221018/scattering-law.h5"))?,
        "parameters",
    )?;
    scatter::complete_end_bins(&mut law)?;
    let pred = hdf5::File::open(base.join("pred1s-20221018.h5"))?;
    let pt = read_vec(&pred, "utc_s")?;
    let lead = read_vec(&pred, "leading_edge_delay_s")?;
    let fits = read_vec(
        &hdf5::File::open(base.join("rd/outline30s-20221018.h5"))?,
        "fit",
    )?;
    let raw = read_vec(&st, "frames")?;
    let ipp = read_vec(&st, "ipp_s")?[0];
    let bias: Vec<f64> = std::fs::read_to_string(&a[7])?
        .lines()
        .filter(|s| !s.is_empty())
        .map(|s| s.split_whitespace().nth(1).unwrap().parse().unwrap())
        .collect();
    ensure!(bias.len() == windows.len());
    let mut rows = Vec::new();
    let mut dwells = vec![[[0.; 3]; 46]; windows.len() * 2];
    for (ch, pol) in ["oc", "sc"].iter().enumerate() {
        let dir = base.join(format!("rd/r240c-20221018-{pol}"));
        let mut files = std::fs::read_dir(dir)?.collect::<std::io::Result<Vec<_>>>()?;
        files.sort_by_key(|e| e.file_name());
        for file in files {
            let h = hdf5::File::open(file.path())?;
            let times = read_vec(&h, "utc_look_start_end_s")?;
            let Some(d) = windows
                .iter()
                .position(|w| times[0] - epoch >= w[0] - 1.5 && times[1] - epoch <= w[1] + 1.5)
            else {
                continue;
            };
            let tm = (times[0] + times[1]) / 2. - epoch;
            let v = geo
                .iter()
                .min_by(|a, b| (a.0 - tm).abs().total_cmp(&(b.0 - tm).abs()))
                .unwrap()
                .1;
            let sr = unit(std::array::from_fn(|i| unit(v.rx)[i] + unit(v.tx)[i]));
            let offset = 280. * (-2. * g.correction(d, sr).1.ln()).sqrt();
            if ch == 0 {
                eprintln!("dwell {d} offset {offset:.0} km");
            }
            if !offset.is_finite() {
                continue;
            }
            let lo = sr[1].atan2(sr[0]).to_degrees();
            let la = sr[2].asin().to_degrees();
            let east = direction(lo + 90., 0.);
            let north = direction(lo + 180., 90. - la);
            let ds = h.dataset("range_doppler_snr")?;
            let nf = ds.shape()[1];
            let power = ds.read_raw::<f32>()?;
            let raw_frame = geo
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| (a.0 - tm).abs().total_cmp(&(b.0 - tm).abs()))
                .unwrap();
            let idx = raw_frame.0;
            let selected = frame::Frame {
                data: raw[36 * idx..36 * (idx + 1)].try_into()?,
            };
            let registered = selected.delay_with_ipp(sr.map(|v| v * R), ipp) + bias[d];
            let model = lunar_sar::interp(&pt, &lead, epoch + raw_frame.1 .0);
            let mut offsets: Vec<_> = fits
                .chunks_exact(6)
                .filter(|r| (r[0] - (tm + epoch)).abs() < 120.)
                .map(|r| r[1])
                .collect();
            ensure!(!offsets.is_empty());
            offsets.sort_by(f64::total_cmp);
            let n = offsets.len();
            let outline = (offsets[n / 2] + offsets[(n - 1) / 2]) * 0.5e-6;
            let delta = (registered - model - outline) * LIGHT / 2.;
            let range: Vec<_> = read_vec(&h, "range_doppler_delay_from_centre_s")?
                .into_iter()
                .map(|s| s * LIGHT / 2. + R - delta)
                .collect();
            let z: Vec<f64> = power
                .chunks_exact(nf)
                .map(|r| r.iter().map(|x| *x as f64).sum::<f64>() / nf as f64)
                .collect();
            let mut off: Vec<_> = range
                .iter()
                .zip(&z)
                .filter(|(r, _)| **r < -10. && **r > -65.)
                .map(|(_, p)| *p)
                .collect();
            ensure!(off.len() > 25);
            let baseline = median(&mut off);
            // Each delay row receives the whole annulus. The finite-distance area factor is obtained
            // from the derivative of the spherical path. Evaluate reciprocal gain around that annulus.
            let dist = (dot(v.rx, v.rx).sqrt() + dot(v.tx, v.tx).sqrt()) / 2.;
            for (&dr, &signal) in range.iter().zip(&z) {
                if dr < 0. {
                    continue;
                }
                let path = dist - R + dr;
                let cos_t = (1. - dr * (2. * (dist - R) + dr) / (2. * dist * R)).clamp(-1., 1.);
                let sin_t = (1. - cos_t * cos_t).sqrt();
                let inc = ((dist * cos_t - R) / path)
                    .clamp(-1., 1.)
                    .acos()
                    .to_degrees();
                let k = inc.floor() as usize;
                if k >= 46 {
                    continue;
                }
                let mut received = 0.;
                for j in 0..96 {
                    let (s, c) = (std::f64::consts::TAU * (j as f64 + 0.5) / 96.).sin_cos();
                    let p = std::array::from_fn(|i| {
                        cos_t * sr[i] + sin_t * (c * east[i] + s * north[i])
                    });
                    received += 1. / g.correction(d, p).0[ch];
                }
                let weight = (path / dist) * received / 96.;
                let b = &mut dwells[2 * d + ch][k];
                b[0] += signal - baseline;
                b[1] += weight;
                b[2] += 1.;
            }
        }
    }
    let mut sets: Vec<[Vec<f64>; 2]> = (0..46).map(|_| [Vec::new(), Vec::new()]).collect();
    for d in 0..windows.len() {
        for ch in 0..2 {
            let b = &dwells[2 * d + ch];
            let (s, w) = b[18..23]
                .iter()
                .fold((0., 0.), |(s, w), r| (s + r[0], w + r[1]));
            if s <= 0. || w <= 0. {
                continue;
            }
            for (k, r) in b.iter().enumerate() {
                if r[0] <= 0. || r[1] <= 0. {
                    continue;
                }
                let db = 10. * (r[0] / r[1] / (s / w)).log10();
                rows.extend([d as f64, ch as f64, k as f64 + 0.5, r[2], db]);
                sets[k][ch].push(db);
            }
        }
    }
    let out = hdf5::File::create(&a[5])?;
    out.new_dataset::<f64>()
        .shape((rows.len() / 5, 5))
        .create("dwell_channel_incidence_count_relative_db")?
        .write_raw(&rows)?;
    let ref_law = (18..23)
        .map(|k| scatter::law(k as f64 + 0.5, &law) * (k as f64 + 0.5).to_radians().sin())
        .sum::<f64>()
        / (18..23)
            .map(|k| (k as f64 + 0.5).to_radians().sin())
            .sum::<f64>();
    let mut curves: [Vec<[f64; 2]>; 3] = Default::default();
    let mut summary = Vec::new();
    for (k, set) in sets.iter_mut().enumerate().take(41) {
        let angle = k as f64 + 0.5;
        let model = 10. * (scatter::law(angle, &law) / ref_law).log10();
        let mut r = vec![angle, model];
        for (ch, v) in set.iter_mut().enumerate() {
            v.sort_by(f64::total_cmp);
            r.push(v.len() as f64);
            if v.len() >= 2 {
                let m = v[v.len() / 2];
                curves[ch].push([angle, m]);
                r.extend([m, v[v.len() / 4], v[3 * v.len() / 4]]);
            } else {
                r.extend([f64::NAN; 3]);
            }
        }
        curves[2].push([angle, model]);
        println!("{angle:4.1} deg model {model:6.2} OC {:6.2} [{:5.2},{:5.2}], SC {:6.2} [{:5.2},{:5.2}], {} dwells",r[3],r[4],r[5],r[7],r[8],r[9],r[2]);
        summary.extend(r);
    }
    out.new_dataset::<f64>()
        .shape((41, 10))
        .create("angle_model_n_oc_q50_q25_q75_n_sc_q50_q25_q75")?
        .write_raw(&summary)?;
    text(&out,"method","Measured October 18 range spectra integrated over all recorded Dopplers. Per-look pre-echo background; each channel and dwell referenced to its own 18 to 23 degree annulus. Finite-distance sphere area and per-dwell fitted gain averaged around each annulus. Beam model outside reference footprints and edge timing limit the lowest incidence estimate.")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 9.,
    });
    f.height_mm = 95.;
    let mut p = Panel::new(
        Rect::new(23., 11., 140., 61.),
        Axes::new(
            [0., 40.],
            [-20., 27.],
            "Bistatic incidence angle (degrees)",
            "Power relative to 18–23° (dB)",
        ),
    );
    let cols = ["#087985", "#a55027", "#222222"];
    for (i, pts) in curves.into_iter().enumerate() {
        p.push(Layer::Line(Line::new(pts, cols[i])));
    }
    p.legend = Some(Legend::new(
        ["Measured OC", "Measured SC", "Focusing law"]
            .iter()
            .enumerate()
            .map(|(i, s)| LegendEntry::line(*s, cols[i]))
            .collect(),
    ));
    f.panels.push(p);
    f.save(&a[6])?;
    Ok(())
}
