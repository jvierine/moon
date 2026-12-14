//! Independent monostatic echo budget on common delay gates, including elevation and range.
use anyhow::{ensure, Result};
use lunar_sar::{
    read_vec,
    spice::{norm, sub, Spice},
    text, LIGHT,
};
use rustplotlib::*;
use std::{env, path::Path};
fn med(v: &[f64]) -> f64 {
    let mut x = v.to_vec();
    x.sort_by(f64::total_cmp);
    if x.is_empty() {
        f64::NAN
    } else {
        (x[(x.len() - 1) / 2] + x[x.len() / 2]) / 2.
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = env::args().collect();
    ensure!(
        a.len() == 7,
        "fast-sanya-cal-check SANYA_30S DATA_ROOT KERNELS CSPICE_LIB OUT_H5 FIGURE"
    );
    let f = hdf5::File::open(&a[1])?;
    let sp = Spice::new(&a[4], Path::new(&a[3]), "de440s.bsp")?;
    let h = hdf5::File::create_excl(&a[5])?;
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 9.,
    });
    fig.height_mm = 90.;
    for (which, day) in ["20221018", "20221020"].iter().enumerate() {
        let g = f.group(day)?;
        let get = |k: &str| -> Result<Vec<f64>> { Ok(g.dataset(k)?.read_raw()?) };
        let time = get("utc_s")?;
        let el = get("el_deg")?;
        let az = get("az_deg")?;
        let gates = get("gate_front_us")?;
        let ps = get("power_1ms")?;
        let cnt = get("pulses")?;
        let st = hdf5::File::open(Path::new(&a[2]).join(format!("root-{day}/sector-states.h5")))?;
        let epoch = read_vec(&st, "epoch_utc_s")?[0];
        let stop = if which == 0 { 11942. } else { 6400. };
        let mut obs = Vec::new();
        for (j, &utc) in time.iter().enumerate() {
            if !(0. ..=stop).contains(&(utc - epoch)) || cnt[j] < 100. {
                continue;
            }
            let et = sp.et(utc)?;
            let delay = sp.echo(et, 1)?;
            let range = sp.echo(et, 0)? * LIGHT / 2.;
            let mut edge = delay.rem_euclid(0.060) * 1000. - gates[j] / 1000.;
            if edge > 30. {
                edge -= 60.;
            }
            let mut noise = vec![];
            for k in 0..20 {
                let dr = k as f64 - edge;
                if dr > 14.6 || dr < -2. {
                    noise.push(ps[j * 20 + k]);
                }
            }
            let b = med(&noise);
            if !b.is_finite() {
                continue;
            }
            let mut sum = 0.;
            let mut w = 0.;
            for k in 0..20 {
                let rel = k as f64 - edge;
                let overlap = (rel + 1.).min(9.) - rel.max(5.);
                if overlap > 0. {
                    sum += overlap * (ps[j * 20 + k] - b);
                    w += overlap;
                }
            }
            let signed = if w > 3.999 { sum / w } else { f64::NAN };
            let gain = el[j].to_radians().sin().powf(2.74);
            // Average the azimuthal annuli illuminated in the 5 to 9 ms window.
            // Mid-chirp delays run 4 to 8 ms behind the leading edge. Compare a common
            // 440 MHz steering table on both legs to the elevation-only model.
            let bounced = et - range / LIGHT;
            let moon = sp.rotate(
                "J2000",
                "ITRF93",
                et,
                sub(sp.position("MOON", bounced)?, sp.site(et)?),
            )?;
            let (lat, lon) = (18.3492f64.to_radians(), 109.6222f64.to_radians());
            let (x, y, z) = (
                moon[0] / norm(moon),
                moon[1] / norm(moon),
                moon[2] / norm(moon),
            );
            let (me, mn) = (
                -lon.sin() * x + lon.cos() * y,
                -lat.sin() * (lon.cos() * x + lon.sin() * y) + lat.cos() * z,
            );
            let azimuth = az[j].to_radians();
            let elevation = el[j].to_radians();
            let c = elevation.cos();
            let (east, north) = (c * azimuth.sin(), c * azimuth.cos());
            let q = 440e6 / 430219300.;
            let mut pattern = 0.;
            let (up, ce) = (1. - me * me - mn * mn, (me * me + mn * mn).sqrt());
            let se = up.max(0.).sqrt();
            for ii in 0..8 {
                let cos_inc = 1. - (4. + (ii as f64 + 0.5) * 0.5) * 1e-3 * LIGHT / (2. * 1737.4);
                let alpha = 1737.4 / range * (1. - cos_inc.powi(2)).max(0.).sqrt();
                for jj in 0..96 {
                    let (sa, ca) = (std::f64::consts::TAU * jj as f64 / 96.).sin_cos();
                    let e = me + alpha * (mn * ca - me * se * sa) / ce;
                    let n = mn + alpha * (-me * ca - mn * se * sa) / ce;
                    let b = ((e - q * east) / 1.07f64.to_radians()).powi(2)
                        + ((n - q * north) / 1.46f64.to_radians()).powi(2);
                    pattern += (-8. * 2f64.ln() * b).exp() / (8. * 96.);
                }
            }
            let corrected = signed / gain * (range / 385000.).powi(4);
            obs.push([
                utc,
                el[j],
                range,
                edge,
                signed,
                gain,
                corrected,
                b,
                cnt[j],
                pattern,
                corrected / pattern,
            ]);
        }
        ensure!(!obs.is_empty());
        let name = format!("day_{day}");
        h.new_dataset::<f64>()
            .shape((obs.len(), 11))
            .create(name.as_str())?
            .write_raw(&obs.iter().flatten().copied().collect::<Vec<_>>())?;
        let good: Vec<_> = obs
            .iter()
            .filter(|r| r[6].is_finite() && r[6] > 0.)
            .collect();
        let vals: Vec<_> = good.iter().map(|r| 10. * r[6].log10()).collect();
        let centre = med(&vals);
        let ts: Vec<_> = good
            .iter()
            .map(|r| [(r[0] - epoch) / 60., 10. * r[6].log10() - centre])
            .collect();
        let mut p = Panel::new(
            Rect::new(16. + 86. * which as f64, 13., 68., 49.),
            Axes::new(
                [0., stop / 60.],
                [-10., 10.],
                "Elapsed time (min)",
                if which == 0 {
                    "Relative echo power (dB)"
                } else {
                    ""
                },
            ),
        );
        p.push(Layer::Line(Line::new(ts, "#137d85")));
        let squint_centre = med(&good.iter().map(|r| 10. * r[10].log10()).collect::<Vec<_>>());
        p.push(Layer::Line(Line::new(
            good.iter()
                .map(|r| [(r[0] - epoch) / 60., 10. * r[10].log10() - squint_centre])
                .collect::<Vec<_>>(),
            "#a55027",
        )));
        if which == 0 {
            p.legend = Some(Legend::new(vec![
                LegendEntry::line("Elevation", "#137d85"),
                LegendEntry::line("Elevation + steering", "#a55027"),
            ]));
        }
        fig.panels.push(p);
        fig.labels.push(Label::new(
            if which == 0 {
                "18 October"
            } else {
                "20 October"
            },
            48. + 86. * which as f64,
            5.,
        ));
        let windows = if which == 0 {
            std::fs::read_to_string(Path::new(&a[2]).join("centres/20221018-one/windows.txt"))?
        } else {
            "south 0 6400".into()
        };
        println!("{day}: {}/{} common-delay measurements, median {:.2} dB counts² after elevation and range correction",good.len(),obs.len(),centre);
        for l in windows.lines() {
            let a: Vec<_> = l.split_whitespace().collect();
            let v: Vec<_> = good
                .iter()
                .filter(|r| {
                    r[0] - epoch >= a[1].parse::<f64>().unwrap()
                        && r[0] - epoch < a[2].parse::<f64>().unwrap()
                })
                .collect();
            let d = |i| med(&v.iter().map(|r: &&&[f64; 11]| r[i]).collect::<Vec<_>>());
            if !v.is_empty() {
                println!("{} {} bins, elevation {:.2} deg, 2-way elevation gain {:+.2} dB, corrected echo {:+.2} dB relative to session, squint-corrected {:.2} dB counts²",a[0],v.len(),d(1),10.*d(5).log10(),10.*d(6).log10()-centre,10.*d(10).log10());
            }
        }
    }
    text(&h,"columns","UTC s, commanded SYISR elevation deg, one-way centre range km, predicted leading-edge ms relative to gate, measured excess in 5..9 ms common delay interval counts squared, sin(elevation)^2.74 two-way power, range/elevation corrected counts squared, independent background, pulse count, two-way steering power gain model, range/elevation/steering corrected counts squared")?;
    fig.save(&a[6])?;
    Ok(())
}
