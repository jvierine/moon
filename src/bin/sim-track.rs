//! Compare the simulated leakage of one opposite-hemisphere point scatterer with its predicted
//! track (hemi-leak --delta).
//!
//! sim-track SIM_PATCH_H5 TRACK_H5 [--png PREFIX]
//! For every look and every 20th track sample inside the patch, the simulated look power is
//! searched across the local track direction (+-2 km, 25 m steps, bilinear) for its peak. Prints
//! per look: number of samples, mean and standard deviation of the cross-track offset of the
//! simulated peak from the predicted track (positive to the left of the direction of motion), the
//! mean peak power relative to the look's mean power, and the correlation of the peak power with
//! the predicted Hann^2 weight. --png writes PREFIX-look{k}-sim.png and PREFIX-look{k}-pred.png
//! (the track rasterised with its weights, 1-cell Gaussian), dB relative to the 99.9th percentile.
use anyhow::{ensure, Result};
use lunar_sar::*;

fn bil(img: &[f64], n: usize, x: f64, y: f64) -> f64 {
    if x < 0. || y < 0. || x >= (n - 1) as f64 || y >= (n - 1) as f64 {
        return f64::NAN;
    }
    let (i, j) = (x as usize, y as usize);
    let (tx, ty) = (x - i as f64, y - j as f64);
    img[j * n + i] * (1. - tx) * (1. - ty) + img[j * n + i + 1] * tx * (1. - ty) + img[(j + 1) * n + i] * (1. - tx) * ty + img[(j + 1) * n + i + 1] * tx * ty
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let png = a.iter().position(|v| v == "--png").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    ensure!(a.len() == 3, "usage: sim-track SIM_PATCH_H5 TRACK_H5 [--png PREFIX]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let (looks, n) = (ds.shape()[0], ds.shape()[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let d = east[1] - east[0];
    let tr = hdf5::File::open(&a[2])?.dataset("track_look_time_east_north_weight")?.read_raw::<f64>()?;
    let rows: Vec<&[f64]> = tr.chunks_exact(5).collect();
    for k in 0..looks {
        let img: Vec<f64> = p[k * n * n..(k + 1) * n * n].to_vec();
        let fin: Vec<f64> = img.iter().copied().filter(|v| v.is_finite()).collect();
        let mean = fin.iter().sum::<f64>() / fin.len().max(1) as f64;
        let tk: Vec<&&[f64]> = rows.iter().filter(|r| r[0] as usize == k).collect();
        let (mut offs, mut pk, mut wt) = (Vec::new(), Vec::new(), Vec::new());
        for q in (1..tk.len().saturating_sub(1)).step_by(20) {
            let (e, nn, w) = (tk[q][2], tk[q][3], tk[q][4]);
            let (de, dn) = (tk[q + 1][2] - tk[q - 1][2], tk[q + 1][3] - tk[q - 1][3]);
            let l = de.hypot(dn);
            if l <= 0. {
                continue;
            }
            let (ne, nnn) = (-dn / l, de / l);
            let mut best = (f64::NEG_INFINITY, 0.);
            for s in -80..=80 {
                let o = s as f64 * 0.025;
                let v = bil(&img, n, (e + o * ne - east[0]) / d, (nn + o * nnn - east[0]) / d);
                if v.is_finite() && v > best.0 {
                    best = (v, o);
                }
            }
            if best.0.is_finite() {
                offs.push(best.1);
                pk.push(best.0 / mean);
                wt.push(w);
            }
        }
        if offs.is_empty() {
            println!("look {}: track not in the patch", k + 1);
            continue;
        }
        let m = offs.len() as f64;
        let mo = offs.iter().sum::<f64>() / m;
        let so = (offs.iter().map(|x| (x - mo).powi(2)).sum::<f64>() / m).sqrt();
        let mp = pk.iter().sum::<f64>() / m;
        let mw = wt.iter().sum::<f64>() / m;
        let (mut xy, mut xx, mut yy) = (0., 0., 0.);
        for i in 0..pk.len() {
            xy += (pk[i] - mp) * (wt[i] - mw);
            xx += (wt[i] - mw).powi(2);
            yy += (pk[i] - mp).powi(2);
        }
        println!("look {}: {} samples; cross-track offset of the simulated peak {:+.3} +- {:.3} km; peak power {:.1} x look mean; correlation with Hann^2 weight {:+.2}", k + 1, offs.len(), mo, so, mp, xy / (xx * yy).sqrt());
        if let Some(pre) = &png {
            let mut pred = vec![0f64; n * n];
            for r in &tk {
                let (fx, fy) = ((r[2] - east[0]) / d, (r[3] - east[0]) / d);
                let (i0, j0) = (fx.round() as i64, fy.round() as i64);
                for j in j0 - 2..=j0 + 2 {
                    for i in i0 - 2..=i0 + 2 {
                        if i < 0 || j < 0 || i >= n as i64 || j >= n as i64 {
                            continue;
                        }
                        let g = (-0.5 * ((i as f64 - fx).powi(2) + (j as f64 - fy).powi(2))).exp();
                        pred[j as usize * n + i as usize] += r[4] * g;
                    }
                }
            }
            render(&format!("{pre}-look{}-sim.png", k + 1), &img, &east)?;
            render(&format!("{pre}-look{}-pred.png", k + 1), &pred, &east)?;
        }
    }
    Ok(())
}

fn render(path: &str, img: &[f64], east: &[f64]) -> Result<()> {
    use rustplotlib::*;
    let n = east.len();
    let mut fin: Vec<f64> = img.iter().copied().filter(|v| v.is_finite() && *v > 0.).collect();
    if fin.len() < 10 {
        return Ok(());
    }
    fin.sort_by(f64::total_cmp);
    let top = fin[fin.len() * 999 / 1000].max(1e-300);
    let shown: Vec<f64> = img.iter().map(|v| if v.is_finite() && *v > 0. { (10. * (v / top).log10()).clamp(-30., 0.) } else { -30. }).collect();
    let d = east[1] - east[0];
    let edges: Vec<f64> = (0..=n).map(|i| east[0] - 0.5 * d + i as f64 * d).collect();
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 120., font_pt: 9. });
    fig.width_mm = 120.;
    fig.height_mm = 128.;
    fig.raster_dpi = 200.;
    let sc = fig.scale(Scale::new([-30., 0.], Normalization::Linear, power_colormap())?);
    let mut ax = Axes::new([edges[0], edges[n]], [edges[0], edges[n]], "East (km)", "North (km)");
    ax.xticks = vec![-50., 0., 50.];
    ax.yticks = vec![-50., 0., 50.];
    let mut panel = Panel::new(Rect::new(18., 6., 94., 94.), ax);
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, shown, sc)?));
    fig.panels.push(panel);
    let mut bar = Colorbar::new(Rect::new(18., 112., 94., 2.), sc, "Power relative to the 99.9th percentile (dB)".to_string(), vec![-30., -20., -10., 0.]);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(path)?;
    Ok(())
}
