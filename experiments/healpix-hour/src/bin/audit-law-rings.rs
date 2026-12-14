//! Compare the original incidence-angle gain against a stronger smooth fit.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, scatter, text};
use rustplotlib::*;
use std::path::Path;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(args.len() == 2, "provide the ring audit directory");
    let root = Path::new(&args[1]);
    let original = hdf5::File::open(root.join("original-law.h5"))?;
    let old = read_vec(&original, "parameters")?;
    let angles = read_vec(&original, "incidence_deg")?;
    let measured = read_vec(&original, "excess_snr_range_area_corrected")?;
    ensure!(old.len() == 90 && angles.len() == 90 && measured.len() == 90);
    let smoothstep = |x: f64| {
        let x = x.clamp(0., 1.);
        x * x * (3. - 2. * x)
    };
    let penalty = |i: usize| {
        let theta = i as f64 + 0.5;
        let interior = smoothstep((theta - 25.) / 20.) * smoothstep((81. - theta) / 15.);
        let limb = smoothstep((theta - 84.) / 5.);
        60. * (2500.0_f64 / 60.).powf(interior) * (4.0_f64 / 60.).powf(limb)
    };

    let (smooth, rms) = scatter::fit_with_curvature_weights(&angles, &measured, penalty);
    ensure!(smooth.iter().all(|v| v.is_finite()) && rms.is_finite());
    let out = hdf5::File::create(root.join("limb-refined-law.h5"))?;
    save_vec(&out, "parameters", &smooth)?;
    save_vec(&out, "incidence_deg", &angles)?;
    save_vec(&out, "excess_snr_range_area_corrected", &measured)?;
    save_vec(&out, "reference", &[45., scatter::law(45., &smooth)])?;
    save_vec(&out, "fit_rms_db", &[rms])?;
    text(&out, "model", "Robust empirical fit to the same range/area-corrected measurements; log-power second-difference penalty 60 near both ends, smoothly increasing to 2500 in the interior and tapering to 4 at the limb. Normalize complex voltage by sqrt(S(45 degrees)/S(theta)).")?;
    let correction = |theta: f64, p: &[f64]| {
        10. * (scatter::law(45., p) / scatter::law(theta.max(3.), p)).log10()
    };
    let curve = |p: &[f64]| {
        (0..=900)
            .map(|i| {
                let t = i as f64 / 10.;
                [t, correction(t, p)]
            })
            .collect::<Vec<_>>()
    };
    let previous = curve(&old);
    let candidate = curve(&smooth);
    let difference: Vec<_> = previous
        .iter()
        .zip(&candidate)
        .map(|(a, b)| [a[0], b[1] - a[1]])
        .collect();
    let max = difference.iter().map(|p| p[1].abs()).fold(0., f64::max);
    let ymin = previous
        .iter()
        .chain(&candidate)
        .map(|v| v[1])
        .fold(f64::INFINITY, f64::min);
    let ymax = previous
        .iter()
        .chain(&candidate)
        .map(|v| v[1])
        .fold(f64::NEG_INFINITY, f64::max);
    let mut figure = Figure::new(IntendedUse::ArticleWide);
    figure.width_mm = 200.;
    figure.height_mm = 124.;
    let mut top = Panel::new(
        Rect::new(31., 16., 160., 43.),
        Axes::new(
            [0., 90.],
            [ymin.floor(), ymax.ceil()],
            "",
            "Power correction (dB)",
        ),
    );
    top.push(Layer::Line(Line::new(previous, "#777777")));
    top.push(Layer::Line(Line::new(candidate, "#007a91")));
    figure.panels.push(top);
    let span = max.ceil().max(1.);
    let mut lower = Panel::new(
        Rect::new(31., 72., 160., 36.),
        Axes::new(
            [0., 90.],
            [-span, span],
            "Incidence angle (deg)",
            "Change (dB)",
        ),
    );
    lower.push(Layer::Line(Line::new(vec![[0., 0.], [90., 0.]], "#aaaaaa")));
    lower.push(Layer::Line(Line::new(difference, "#007a91")));
    figure.panels.push(lower);
    figure.labels.push(Label::new(
        "Original (gray) and smoother fit (blue)",
        111.,
        6.,
    ));
    figure.save(root.join("limb-refined-law-comparison.png"))?;
    let geometry = hdf5::File::open(root.parent().unwrap().join("geometry-rust.h5"))?;
    let times = read_vec(&geometry, "utc_s")?;
    let delays = read_vec(&geometry, "center_delay_s")?;
    let epoch = chrono::DateTime::parse_from_rfc3339("2026-11-27T19:30:00Z")?.timestamp() as f64;
    let k = times
        .iter()
        .enumerate()
        .min_by(|a, b| (a.1 - epoch).abs().total_cmp(&(b.1 - epoch).abs()))
        .unwrap()
        .0;
    let distance = delays[k] * lunar_sar::LIGHT / 2.;
    let radius = 1737.4_f64;
    let range = |theta: f64| {
        let t = theta.to_radians();
        let transverse = radius * t.sin();
        radius * (1. - t.cos())
            - transverse * transverse
                / (distance + (distance * distance - transverse * transverse).sqrt())
    };
    let measured_curve: Vec<_> = angles
        .iter()
        .zip(&measured)
        .filter(|(a, p)| a.is_finite() && p.is_finite() && **p > 0.)
        .map(|(&a, &p)| [range(a), 10. * p.log10()])
        .collect();
    let last = measured_curve.iter().map(|p| p[0]).fold(0., f64::max);
    let smooth_curve: Vec<_> = (0..=900)
        .map(|i| {
            let angle = i as f64 / 10.;
            [range(angle), 10. * scatter::law(angle, &smooth).log10()]
        })
        .collect();
    let residual: Vec<_> = angles
        .iter()
        .zip(&measured)
        .filter(|(a, p)| a.is_finite() && **a >= 3. && p.is_finite() && **p > 0.)
        .map(|(&a, &p)| [range(a), 10. * (p / scatter::law(a, &smooth)).log10()])
        .collect();
    let ymin = measured_curve
        .iter()
        .chain(&smooth_curve)
        .map(|p| p[1])
        .fold(f64::INFINITY, f64::min)
        .floor();
    let ymax = measured_curve
        .iter()
        .chain(&smooth_curve)
        .map(|p| p[1])
        .fold(f64::NEG_INFINITY, f64::max)
        .ceil();
    let xmax = range(90.).ceil();
    let resmax = residual
        .iter()
        .map(|p| p[1].abs())
        .fold(1., f64::max)
        .ceil();
    let mut overlay = Figure::new(IntendedUse::ArticleWide);
    overlay.width_mm = 210.;
    overlay.height_mm = 133.;
    let mut top = Panel::new(
        Rect::new(32., 16., 164., 54.),
        Axes::new([0., xmax], [ymin, ymax], "", "Excess SNR (dB)"),
    );
    top.push(Layer::Line(Line::new(measured_curve, "#555555")));
    let split = smooth_curve.partition_point(|p| p[0] <= last);
    top.push(Layer::Line(Line::new(
        smooth_curve[..split].to_vec(),
        "#007a91",
    )));
    top.push(Layer::Line(Line::new(
        smooth_curve[split.saturating_sub(1)..].to_vec(),
        "#a2c4cc",
    )));

    overlay.panels.push(top);
    let mut bottom = Panel::new(
        Rect::new(32., 83., 164., 32.),
        Axes::new(
            [0., xmax],
            [-resmax, resmax],
            "One-way range behind leading edge (km)",
            "Residual (dB)",
        ),
    );
    bottom.push(Layer::Line(Line::new(
        vec![[0., 0.], [xmax, 0.]],
        "#aaaaaa",
    )));
    let terminal = residual.last().unwrap()[1];
    bottom.push(Layer::Line(Line::new(residual, "#555555")));
    overlay.panels.push(bottom);
    overlay.labels.push(Label::new(
        "Measured annular power (gray) and candidate smooth fit (blue)",
        114.,
        6.,
    ));
    println!("Last measured bin residual: {terminal:.3} dB");
    overlay.save(root.join("measured-power-and-limb-refined-fit.png"))?;
    println!("Maximum correction change: {max:.3} dB; robust fit RMS: {rms:.3} dB");
    Ok(())
}
