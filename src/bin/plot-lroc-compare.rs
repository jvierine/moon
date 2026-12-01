//! Side-by-side comparison of LROC WAC and radar power on the same patch grid.
//!
//! plot-lroc-compare RADAR_H5 LROC_H5 OUTPUT [TITLE] [--look K | --looks A B]
//! Left: LROC WAC DN. Right: radar look K (1-based), the mean linear power of looks A..=B, or by
//! default of all looks, in dB relative to its median. Each panel has its own 1-99 percent gray scale.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;

fn percentiles(v: &[f64]) -> (f64, f64) {
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    s.sort_by(f64::total_cmp);
    (s[s.len() / 100], s[s.len() * 99 / 100])
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let look: Option<usize> = a.iter().position(|v| v == "--look").map(|i| {
        let k = a[i + 1].parse().unwrap();
        a.drain(i..i + 2);
        k
    });
    let span: Option<(usize, usize)> = a.iter().position(|v| v == "--looks").map(|i| {
        let r = (a[i + 1].parse().unwrap(), a[i + 2].parse().unwrap());
        a.drain(i..i + 3);
        r
    });
    ensure!(a.len() >= 4, "usage: plot-lroc-compare RADAR_H5 LROC_H5 OUTPUT [TITLE] [--look K]");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("normalized_look_power")?;
    let s = ds.shape();
    let (looks, n) = (s[0], s[1]);
    let p = ds.read_raw::<f64>()?;
    let east = read_vec(&h, "east_km")?;
    let north = read_vec(&h, "north_km")?;
    let centre = read_vec(&h, "centre_lon_lat_deg")?;
    let utc = read_vec(&h, "utc_look_start_end_s")?;
    let l = hdf5::File::open(&a[2])?;
    let lroc = l.dataset("lroc_wac")?.read_raw::<f64>()?;
    ensure!(lroc.len() == n * n && read_vec(&l, "east_km")? == east, "grids differ");
    let lin: Vec<f64> = match look {
        Some(k) => {
            ensure!((1..=looks).contains(&k), "look out of range");
            p[(k - 1) * n * n..k * n * n].to_vec()
        }
        None => {
            let (k0, k1) = span.unwrap_or((1, looks));
            ensure!(1 <= k0 && k0 <= k1 && k1 <= looks, "look range out of range");
            let m = k1 - k0 + 1;
            (0..n * n)
                .map(|i| {
                    let v: Vec<f64> = (k0 - 1..k1).map(|k| p[k * n * n + i]).filter(|x| x.is_finite()).collect();
                    if v.len() == m { v.iter().sum::<f64>() / m as f64 } else { f64::NAN }
                })
                .collect()
        }
    };
    let mut fin: Vec<f64> = lin.iter().copied().filter(|x| x.is_finite() && *x > 0.).collect();
    fin.sort_by(f64::total_cmp);
    let med = fin[fin.len() / 2];
    let db: Vec<f64> = lin.iter().map(|&x| if x.is_finite() && x > 0. { 10. * (x / med).log10() } else { f64::NAN }).collect();
    let (dlo, dhi) = percentiles(&db);
    let (llo, lhi) = percentiles(&lroc);
    let step = east[1] - east[0];
    let edges = |x: &[f64]| (0..=x.len()).map(|i| x[0] + (i as f64 - 0.5) * step).collect::<Vec<_>>();
    let (xe, ye) = (edges(&east), edges(&north));
    let width = xe[xe.len() - 1] - xe[0];
    let tick = [10., 20., 30., 50., 100.].into_iter().find(|t| width / t <= 5.).unwrap_or(200.);
    let ticks: Vec<f64> = ((xe[0] / tick).ceil() as i32..=(xe[xe.len() - 1] / tick).floor() as i32).map(|i| i as f64 * tick).collect();

    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 250.;
    fig.height_mm = 178.;
    fig.raster_dpi = 200.;
    let sl = fig.scale(Scale::new([llo, lhi], Normalization::Linear, power_colormap())?);
    let sr = fig.scale(Scale::new([dlo, dhi], Normalization::Linear, power_colormap())?);
    let size = 105.;
    for (j, (vals, sc, xlabel)) in [
        (lroc.iter().map(|x| x.clamp(llo, lhi)).collect::<Vec<_>>(), sl, "East of patch centre (km)"),
        (db.iter().map(|x| if x.is_finite() { x.clamp(dlo, dhi) } else { dlo }).collect::<Vec<_>>(), sr, "East of patch centre (km)"),
    ]
    .into_iter()
    .enumerate()
    {
        let mut ax = Axes::new([xe[0], xe[xe.len() - 1]], [ye[0], ye[ye.len() - 1]], xlabel, if j == 0 { "North of patch centre (km)" } else { "" });
        ax.xticks = ticks.clone();
        ax.yticks = ticks.clone();
        let mut panel = Panel::new(Rect::new(24. + j as f64 * (size + 14.), 40., size, size), ax);
        panel.push(Layer::Pcolormesh(Field::new(xe.clone(), ye.clone(), vals, sc)?));
        fig.panels.push(panel);
    }
    let radar_label = match look {
        Some(k) => format!("Radar look {k}: {} to {} UTC", &stamp(utc[2 * (k - 1)])[11..16], &stamp(utc[2 * k - 1])[11..16]),
        None => match span {
            Some((k0, k1)) => format!("Radar, mean of looks {k0}-{k1} ({} to {} UTC)", &stamp(utc[2 * (k0 - 1)])[11..16], &stamp(utc[2 * k1 - 1])[11..16]),
            None => format!("Radar, mean of {looks} looks"),
        },
    };
    let mut bar = Colorbar::new(Rect::new(24. + size + 14., 158., size, 2.), sr, "Radar power relative to median (dB)".to_string(), {
        let st = [1., 2., 4., 5., 10.].into_iter().find(|s| (dhi - dlo) / s <= 6.).unwrap_or(20.);
        ((dlo / st).ceil() as i32..=(dhi / st).floor() as i32).map(|i| i as f64 * st).collect()
    });
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let title = a.get(4).map(|s| s.as_str()).unwrap_or("Patch");
    fig.heading(
        format!("{title}: {:.2}° {}, {:.2}° E", centre[1].abs(), if centre[1] < 0. { "S" } else { "N" }, centre[0].rem_euclid(360.)),
        Some(&format!("Left: LROC WAC mosaic. Right: {radar_label}, on LOLA LDEM\\_64, bias-corrected geometry, no registration shift{}", if h.dataset("doppler_notch_length_keep_km").is_ok() { ", Doppler-smooth structure filtered" } else { "" })),
    )?;
    fig.save(&a[3])?;
    Ok(())
}
