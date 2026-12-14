//! Forward-project the calibrated map into native range gates and compare to independent pulse powers.
use anyhow::{ensure, Result};
use lunar_sar::{cheby, read_vec, text, LIGHT};
use rustplotlib::*;
use std::{fs, path::Path};
#[allow(dead_code)]
#[path = "patch_support/frame.rs"]
mod frame;
#[path = "fast_support/gain.rs"]
mod gain;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn conventional_median(v: &mut [f64]) -> f64 {
    v.sort_unstable_by(f64::total_cmp);
    let n = v.len();
    (v[(n - 1) / 2] + v[n / 2]) / 2.
}
fn unit(v: V) -> V {
    let len = dot(v, v).sqrt();
    v.map(|x| x / len)
}
fn bisector(v: View) -> V {
    let a = unit(v.rx);
    let b = unit(v.tx);
    unit(std::array::from_fn(|i| a[i] + b[i]))
}
fn f64s(p: &Path) -> Result<Vec<f64>> {
    let b = fs::read(p)?;
    ensure!(b.len() % 8 == 0);
    Ok(b.chunks_exact(8)
        .map(|v| f64::from_le_bytes(v.try_into().unwrap()))
        .collect())
}
#[derive(Copy, Clone, Default)]
struct Bin {
    power: f64,
    n: usize,
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a.len()==10,"fast-specular-closure SAMPLES DATA_ROOT WINDOWS DELAY_BIASES BASE_GAIN OVERLAP_GAIN WIDE OUTPUT_HDF5 PLOT");
    let wide = Raster::open(Path::new(&a[7]), ["oc_sigma0", "sc_sigma0"])?;
    let gain = gain::Gain::open(&a[5], &a[6])?;
    let st = hdf5::File::open(Path::new(&a[2]).join("root-20221018/sector-states.h5"))?;
    let raw = read_vec(&st, "frames")?;
    let views = views(&st)?;
    let epoch = read_vec(&st, "epoch_utc_s")?[0];
    let ipp = read_vec(&st, "ipp_s")?[0];
    let delays: Vec<_> = raw
        .chunks_exact(36)
        .zip(&views)
        .map(|(d, (_, v))| {
            frame::Frame {
                data: d.try_into().unwrap(),
            }
            .delay_with_ipp(bisector(*v).map(|x| x * R), ipp)
        })
        .collect();
    let co: Vec<_> = delays.chunks_exact(13).map(cheby::fit).collect();
    let windows: Vec<_> = fs::read_to_string(&a[3])?
        .lines()
        .filter(|s| !s.trim().is_empty())
        .map(|l| {
            let w: Vec<_> = l.split_whitespace().collect();
            [w[1].parse::<f64>().unwrap(), w[2].parse::<f64>().unwrap()]
        })
        .collect();
    let biases: Vec<_> = fs::read_to_string(&a[4])?
        .lines()
        .filter(|s| !s.is_empty())
        .map(|l| l.split_whitespace().nth(1).unwrap().parse::<f64>().unwrap())
        .collect();
    ensure!(biases.len() == windows.len() && windows.len() == 12);
    const K: usize = 16;
    let mut bins = [[[Bin::default(); K]; 2]; 12];
    let mut off = [[Bin::default(); 2]; 12];
    let mut pulses = [0; 12];
    let mut files = fs::read_dir(&a[1])?.collect::<std::io::Result<Vec<_>>>()?;
    files.sort_by_key(|f| f.file_name());
    let mut nr = 0;
    for file in files {
        let dir = file.path();
        if !file.file_name().to_string_lossy().starts_with("rank-") {
            continue;
        }
        nr += 1;
        let utc = f64s(&dir.join("utc_s"))?;
        let gate = f64s(&dir.join("gate_delay_s"))?;
        let valid = fs::read(dir.join("valid"))?;
        let volts = [fs::read(dir.join("oc"))?, fs::read(dir.join("sc"))?];
        ensure!(
            utc.len() == valid.len()
                && gate.len() == utc.len()
                && volts.iter().all(|v| v.len() == utc.len() * 800 * 8)
        );
        for n in 0..utc.len() {
            if valid[n] == 0 {
                continue;
            }
            let t = utc[n] - epoch;
            let Some(d) = windows.iter().position(|w| t >= w[0] && t < w[1]) else {
                continue;
            };
            let j = (t / 600.).floor() as usize;
            let edge = cheby::eval(&co[j], (t - 600. * j as f64) / 300. - 1.) + biases[d];
            pulses[d] += 1;
            for k in 0..800 {
                let dr = 0.5 * LIGHT * (gate[n] + (48 + k) as f64 / 375000. - edge);
                let dist = 385000.;
                let cos_t = (1. - dr * (2. * (dist - R) + dr) / (2. * dist * R)).clamp(-1., 1.);
                let ang = ((dist * cos_t - R) / (dist - R + dr))
                    .clamp(-1., 1.)
                    .acos()
                    .to_degrees();
                let z = (ang / 2.).floor() as usize;
                for ch in 0..2 {
                    let b = if dr > -55. && dr < -15. {
                        &mut off[d][ch]
                    } else if dr >= 0. && z < K {
                        &mut bins[d][ch][z]
                    } else {
                        continue;
                    };
                    let start = (n * 800 + k) * 8;
                    let re = f32::from_le_bytes(volts[ch][start..start + 4].try_into()?);
                    let im = f32::from_le_bytes(volts[ch][start + 4..start + 8].try_into()?);
                    let power = (re as f64).powi(2) + (im as f64).powi(2);
                    ensure!(power.is_finite());
                    b.power += power;
                    b.n += 1;
                }
            }
        }
    }
    ensure!(nr == 168, "expected 168 source shards, got {nr}");
    let mut rows = Vec::new();
    let mut all: Vec<[Vec<[f64; 4]>; 2]> = (0..K).map(|_| [vec![], vec![]]).collect();
    for (d, window) in windows.iter().enumerate() {
        let frames: Vec<_> = views
            .iter()
            .filter(|v| v.0 >= window[0] && v.0 <= window[1])
            .collect();
        for ch in 0..2 {
            let mut measured = [0.; K];
            let mut predicted = [0.; K];
            let mut area = [0.; K];
            let mut cover = [0.; K];
            let noise = off[d][ch].power / off[d][ch].n as f64;
            for k in 0..K {
                let b = bins[d][ch][k];
                measured[k] = b.power / b.n as f64 - noise;
                let (mut ps, mut gain_area, mut valid_area) = (0., 0., 0.);
                for (_, v) in &frames {
                    let sr = bisector(*v);
                    let lon = sr[1].atan2(sr[0]).to_degrees();
                    let lat = sr[2].asin().to_degrees();
                    let east = direction(lon + 90., 0.);
                    let north = direction(lon + 180., 90. - lat);
                    let dist = (dot(v.rx, v.rx).sqrt() + dot(v.tx, v.tx).sqrt()) / 2.;
                    for j in 0..4 {
                        let inc = (2. * k as f64 + (j as f64 + 0.5) / 2.).to_radians();
                        let theta = inc - (R / dist * inc.sin()).asin();
                        let (st, ct) = theta.sin_cos();
                        for az in 0..192 {
                            let (s, c) =
                                (std::f64::consts::TAU * (az as f64 + 0.5) / 192.).sin_cos();
                            let p = std::array::from_fn(|i| {
                                ct * sr[i] + st * (c * east[i] + s * north[i])
                            });
                            let w = st / gain.correction(d, p).0[ch];
                            gain_area += w;
                            let (x, y) = xy(p);
                            if let Some(i) = wide.at(x, y) {
                                let val = wide.p[ch][i];
                                if val.is_finite() {
                                    ps += w * val as f64;
                                    valid_area += w;
                                }
                            }
                        }
                    }
                }
                let mut geom = 0.;
                for j in 0..4 {
                    let inc = (2. * k as f64 + (j as f64 + 0.5) / 2.).to_radians();
                    geom += (inc - (R / 385000. * inc.sin()).asin()).sin();
                }
                area[k] = gain_area / (geom * 192. * frames.len() as f64);
                predicted[k] = ps / valid_area * area[k];
                cover[k] = valid_area / gain_area;
            }
            let m: f64 = measured[9..12].iter().sum();
            let p: f64 = predicted[9..12].iter().sum();
            let ar: f64 = area[9..12].iter().sum();
            for k in 0..K {
                if measured[k] <= 0. || predicted[k] <= 0. || p <= 0. || m <= 0. {
                    continue;
                }
                let obs = 10. * ((measured[k] / area[k]) / (m / ar)).log10();
                let map = 10. * ((predicted[k] / area[k]) / (p / ar)).log10();
                let delta = obs - map;
                rows.extend([
                    d as f64,
                    ch as f64,
                    2. * k as f64 + 1.,
                    pulses[d] as f64,
                    noise,
                    cover[k],
                    obs,
                    map,
                    delta,
                ]);
                if cover[k] >= 0.90 && cover[9..12].iter().all(|v| *v >= 0.9) {
                    all[k][ch].push([obs, map, delta, d as f64]);
                }
            }
        }
    }
    let h = hdf5::File::create(&a[8])?;
    h.new_dataset::<f64>()
        .shape((rows.len() / 9, 9))
        .create("dwell_ch_angle_pulses_noise_coverage_measured_map_residual_db")?
        .write_raw(&rows)?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 190.,
        font_pt: 9.,
    });
    f.height_mm = 92.;
    let cols = ["#087985", "#a55027"];
    let mut measurements = Vec::new();
    for ch in 0..2 {
        let mut p = Panel::new(
            Rect::new(18. + 89. * ch as f64, 12., 71., 55.),
            Axes::new(
                [0., 32.],
                [-18., 25.],
                "Bistatic incidence angle (degrees)",
                if ch == 0 {
                    "Power relative to 18–24° (dB)"
                } else {
                    ""
                },
            ),
        );
        let mut curves = [vec![], vec![]];
        for k in 0..K {
            let a = 2. * k as f64 + 1.;
            let b = &all[k][ch];
            if b.len() < 3 {
                continue;
            }
            let vals: [f64; 3] = std::array::from_fn(|j| {
                conventional_median(&mut b.iter().map(|r| r[j]).collect::<Vec<_>>())
            });
            let pass: [f64; 2] = std::array::from_fn(|q| {
                let mut v = b
                    .iter()
                    .filter(|r| (r[3] as usize / 6) == q)
                    .map(|r| r[2])
                    .collect::<Vec<_>>();
                if v.is_empty() {
                    f64::NAN
                } else {
                    conventional_median(&mut v)
                }
            });
            for j in 0..2 {
                curves[j].push([a, vals[j]]);
            }
            measurements.extend([
                a,
                ch as f64,
                b.len() as f64,
                vals[0],
                vals[1],
                vals[2],
                pass[0],
                pass[1],
            ]);
            println!("ch {ch} {a:4.1}° {} dwells profile {:+.2} forward {:+.2} residual {:+.2} passes {:+.2}/{:+.2}",b.len(),vals[0],vals[1],vals[2],pass[0],pass[1]);
        }
        for (j, pts) in curves.into_iter().enumerate() {
            p.push(Layer::Line(Line::new(pts, cols[j])));
        }
        if ch == 0 {
            p.legend = Some(Legend::new(vec![
                LegendEntry::line("Native range gates", cols[0]),
                LegendEntry::line("Map prediction", cols[1]),
            ]));
        }
        f.labels.push(Label::new(
            if ch == 0 {
                "Opposite circular"
            } else {
                "Same circular"
            },
            52. + 89. * ch as f64,
            4.,
        ));
        f.panels.push(p);
    }
    h.new_dataset::<f64>()
        .shape((measurements.len() / 8, 8))
        .create("angle_ch_dwells_obs_pred_residual_pass1_pass2_db")?
        .write_raw(&measurements)?;
    text(&h,"method","Independent signed linear-power profiles from every 32nd valid recorded pulse in each shard. Constant off-echo background per dwell and polarization. LROC registered delays. Finite-distance angular binning, sphere, smooth fitted two-station power gain, 192 azimuths, both Doppler branches. Absolute beam gain is extrapolated near the centre. Plot statistics require at least 90 percent weighted annular support.")?;
    f.save(&a[9])?;
    Ok(())
}
