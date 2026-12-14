//! Compare range-locked structure between matched focused maps.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;
use std::path::Path;

fn profile(path: &Path) -> Result<Vec<f64>> {
    let h = hdf5::File::open(path)?;
    let data = read_vec(&h, "signed_power_density_over_reference_noise")?;
    ensure!(data.len() == 1783 * 257);
    Ok(data
        .chunks_exact(257)
        .map(|row| {
            let mut v: Vec<_> = row[75..182]
                .iter()
                .copied()
                .filter(|x| x.is_finite())
                .collect();
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2)
                .filter(|&&x| x > 0.)
                .map_or(f64::NAN, |x| 10. * x.log10())
        })
        .collect())
}

fn detrend(v: &[f64]) -> Vec<f64> {
    (0..v.len())
        .map(|i| {
            let mut numerator = 0.;
            let mut denominator = 0.;
            for (j, &y) in v
                .iter()
                .enumerate()
                .take((i + 31).min(v.len()))
                .skip(i.saturating_sub(30))
            {
                if y.is_finite() {
                    let weight = (-0.5 * ((j as f64 - i as f64) / 10.).powi(2)).exp();
                    denominator += weight;
                    numerator += weight * y;
                }
            }
            v[i] - numerator / denominator
        })
        .collect()
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    ensure!(
        args.len() == 4,
        "usage: compare-ring-profiles ORIGINAL_DIR SMOOTH_DIR OUTPUT.png"
    );
    let a = Path::new(&args[1]);
    let b = Path::new(&args[2]);
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 215.;
    fig.height_mm = 135.;
    let mut traces = Vec::new();
    for name in ["north", "south"] {
        let file = format!("frame-012-{name}.h5");
        let old = detrend(&profile(&a.join(&file))?);
        let new = detrend(&profile(&b.join(&file))?);
        let valid: Vec<_> = (30..1600)
            .filter(|&k| old[k].is_finite() && new[k].is_finite())
            .collect();
        ensure!(!valid.is_empty());
        let rms = |y: &[f64]| {
            (valid.iter().map(|&k| y[k] * y[k]).sum::<f64>() / valid.len() as f64).sqrt()
        };
        let delta: Vec<_> = old.iter().zip(&new).map(|(a, b)| b - a).collect();
        println!(
            "{name}: original {:.4} dB, smooth {:.4} dB, difference {:.4} dB RMS",
            rms(&old),
            rms(&new),
            rms(&delta)
        );
        traces.push((old, new));
    }
    let max = traces
        .iter()
        .flat_map(|(a, b)| a[30..1600].iter().chain(&b[30..1600]))
        .filter(|v| v.is_finite())
        .map(|v| v.abs())
        .fold(0., f64::max)
        .ceil()
        .max(1.);
    for (i, (old, new)) in traces.iter().enumerate() {
        let axes = Axes::new(
            [30., 1600.],
            [-max, max],
            if i == 1 {
                "Range behind leading edge (km)"
            } else {
                ""
            },
            "Residual (dB)",
        );
        let mut panel = Panel::new(Rect::new(28., 16. + 56. * i as f64, 177., 43.), axes);
        for (y, color) in [(old, "#777777"), (new, "#007a91")] {
            panel.push(Layer::Line(Line::new(
                (30..1600)
                    .filter(|&k| y[k].is_finite())
                    .map(|k| [k as f64, y[k]])
                    .collect(),
                color,
            )));
        }
        fig.panels.push(panel);
        fig.labels.push(Label::new(
            if i == 0 { "North focus" } else { "South focus" },
            116.5,
            7. + 56. * i as f64,
        ));
    }
    fig.save(Path::new(&args[3]))?;
    Ok(())
}
