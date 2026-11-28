use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn figure(dir: &Path, psf: bool) -> Result<()> {
    let h = hdf5::File::open(dir.join("focused-maps.h5"))?;
    let focused = read_vec(&h, "focused_power")?;
    let inc = read_vec(&h, "incoherent_subaperture_power")?;
    let synth = read_vec(&h, "synthetic_psf_power")?;
    let n = 81 * 161;
    let reference = if psf {
        1.
    } else {
        focused.iter().chain(&inc).copied().fold(0f64, f64::max)
    };
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 245.;
    f.raster_dpi = 180.;
    let sc = f.scale(Scale::new(
        [if psf { -50. } else { -35. }, 0.],
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?);
    for row in 0..2 {
        for branch in 0..2 {
            let vals: Vec<_> = (0..n)
                .map(|i| {
                    let point = branch * n + i;
                    let power = if psf {
                        synth[point * 2 + row]
                    } else if row == 0 {
                        focused[point]
                    } else {
                        inc[point]
                    };
                    if power > 0. {
                        10. * (power / reference).log10()
                    } else {
                        f64::NEG_INFINITY
                    }
                })
                .collect();
            let hem = if branch == 0 { "North" } else { "South" };
            let mode = if psf {
                if row == 0 {
                    "north target"
                } else {
                    "south target"
                }
            } else if row == 0 {
                "1 hour coherent"
            } else {
                "10 min incoherent"
            };
            let mut ax = Axes::new(
                [-4., 4.],
                [-4., 4.],
                format!("{hem}, {mode}: x (km)"),
                if branch == 0 { "Toward limb (km)" } else { "" },
            );
            ax.xticks = vec![-4., -2., 0., 2., 4.];
            ax.yticks = vec![-4., -2., 0., 2., 4.];
            let mut p = Panel::new(
                Rect::new(25. + branch as f64 * 98., 24. + row as f64 * 101., 82., 82.),
                ax,
            );
            p.push(Layer::Pcolormesh(Field::new(
                (0..=81).map(|i| -4.05 + i as f64 * 0.1).collect(),
                (0..=161).map(|i| -4.025 + i as f64 * 0.05).collect(),
                vals,
                sc,
            )?));
            f.panels.push(p);
        }
    }
    let mut b = Colorbar::new(
        Rect::new(25., 229., 180., 2.),
        sc,
        if psf {
            "Synthetic point response (dB)"
        } else {
            "Power relative to shared image peak (dB)"
        },
        if psf {
            vec![-50., -25., 0.]
        } else {
            vec![-35., -20., 0.]
        },
    );
    b.horizontal = true;
    f.colorbars.push(b);
    f.heading(
        if psf {
            "One-hour branch focusing: synthetic point targets"
        } else {
            "One-hour near-limb surface focusing"
        },
        Some("19:00–20:00 UTC; spherical surface, zero terrain elevation"),
    )?;
    f.save(dir.join(if psf {
        "synthetic-psf.png"
    } else {
        "focused-comparison.png"
    }))?;
    Ok(())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]).join("focused-hour");
    figure(&dir, false)?;
    figure(&dir, true)?;
    Ok(())
}
