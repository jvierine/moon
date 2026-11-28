use anyhow::Result;
use lunar_sar::{mapping::DiskGrid, spice::*, *};
use rustplotlib::*;
use std::path::Path;
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn responses(dir: &Path) -> Result<()> {
    let h = hdf5::File::open(dir.join("ideal-point-responses.h5"))?;
    let p = read_vec(&h, "normalized_power_curves")?;
    let colors = ["#0072b2", "#d55e00", "#009e73", "#cc79a7"];
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 220.;
    f.height_mm = 125.;
    f.raster_dpi = 140.;
    for axis in 0..2 {
        let mut panel = Panel::new(
            Rect::new(24. + axis as f64 * 100., 24., 83., 76.),
            Axes::new(
                [-5., 5.],
                [-40., 0.],
                if axis == 0 {
                    "Range offset (km)"
                } else {
                    "Doppler offset (mHz)"
                },
                if axis == 0 {
                    "Normalized point power (dB)"
                } else {
                    ""
                },
            ),
        );
        for source in 0..8 {
            let offset = (source * 2 + axis) * 401;
            let mut line = Line::new(
                (0..401)
                    .map(|j| {
                        [
                            (j as f64 - 200.) * if axis == 0 { 0.05 } else { 0.05 },
                            10. * p[offset + j].log10(),
                        ]
                    })
                    .collect(),
                colors[source / 2],
            );
            if source % 2 == 1 {
                line.dash = Some("4,3".into());
            }
            panel.push(Layer::Line(line));
        }
        if axis == 0 {
            let mut legend = Legend::new(
                [-1500, -1000, -500, -100]
                    .iter()
                    .zip(colors)
                    .map(|(r, c)| LegendEntry::line(format!("{r} km"), c))
                    .collect(),
            );
            legend.position = LegendPosition::LowerLeft;
            panel.legend = Some(legend);
        }
        f.panels.push(panel);
    }
    f.heading(
        "Ideal twenty-minute point response",
        Some("1 km nominal range filter; Hann aperture; spherical surface"),
    )?;
    f.labels.push(Label::new(
        "Solid: northern branch; dashed: southern branch; legend: range relative to Moon centre",
        110.,
        120.,
    ));
    f.save(dir.join("ideal-point-responses.png"))?;
    Ok(())
}
fn sample(p: &[f64], nr: usize, nf: usize, r: f64, f: f64) -> f64 {
    if r < -0.5 || f < -0.5 || r > nr as f64 - 0.5 || f > nf as f64 - 0.5 {
        return f64::NAN;
    }
    let r = r.clamp(0., nr as f64 - 1. - 1e-9);
    let f = f.clamp(0., nf as f64 - 1. - 1e-9);
    let i = r.floor() as usize;
    let j = f.floor() as usize;
    let a = r - i as f64;
    let b = f - j as f64;
    let mut sum = 0.;
    let mut w = 0.;
    for (di, wi) in [(0, 1. - a), (1, a)] {
        for (dj, wj) in [(0, 1. - b), (1, b)] {
            let v = p[(i + di) * nf + j + dj];
            if v.is_finite() {
                sum += v * wi * wj;
                w += wi * wj;
            }
        }
    }
    if w > 0.99 {
        sum / w
    } else {
        f64::NAN
    }
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]).join("full-20m");
    let h = hdf5::File::open(dir.join("focused-disk.h5"))?;
    let g = DiskGrid::read(&h)?;
    let mut p = read_vec(&h, "focused_power")?;
    let normalized = args.get(2).map(String::as_str) == Some("--normalized");
    if normalized {
        let law = hdf5::File::open(dir.join("scattering-law.h5"))?;
        let signal = read_vec(&law, "expected_scattered_power")?;
        let mask = read_vec(&law, "display_support_mask")?;
        let noise = read_vec(&law, "off_moon_noise_power")?[0];
        for i in 0..p.len() {
            p[i] = if mask[i] > 0. {
                p[i] / (noise + signal[i])
            } else {
                f64::NAN
            };
        }
    }
    let nr = g.grid[0] as usize;
    let nf = g.grid[1] as usize;
    let n = nr * nf;
    let max = if normalized {
        1.
    } else {
        p.iter()
            .copied()
            .filter(|x| x.is_finite())
            .fold(0f64, f64::max)
    };
    let label = if normalized {
        "Measured power / fitted total mean (dB)"
    } else {
        "Power relative to shared branch peak (dB)"
    };
    let ticks = if normalized {
        vec![-10., 0., 10.]
    } else {
        vec![-60., -40., -20., 0.]
    };
    let scale = Scale::new(
        if normalized { [-10., 10.] } else { [-65., 0.] },
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?;
    for b in 0..2 {
        let name = if b == 0 { "north" } else { "south" };
        let hemisphere = if b == 0 { "Northern" } else { "Southern" };
        let data = &p[b * n..(b + 1) * n];
        let mut image = image::RgbaImage::new(1740, 870);
        let ylim = if b == 0 { [0., 1740.] } else { [-1740., 0.] };
        for y in 0..870 {
            for x in 0..1740 {
                let xx = -1740. + (x as f64 + 0.5) * 2.;
                let yy = ylim[1] - (y as f64 + 0.5) * 2.;
                let z2 = 1737.4f64.powi(2) - xx * xx - yy * yy;
                if z2 <= 0. {
                    continue;
                }
                let z = z2.sqrt();
                if z < 1737.4f64.powi(2) / g.d {
                    continue;
                }
                let range = (g.d * g.d + 1737.4f64.powi(2) - 2. * g.d * z).sqrt();
                let r = range - g.d;
                let freq = -2. * 440e6 / LIGHT * g.dd * ((g.d - z) / range - 1.)
                    + 2. * 440e6 / LIGHT * g.d / range * norm(g.ud) * xx;
                let power = sample(
                    data,
                    nr,
                    nf,
                    (r - g.grid[2]) / g.grid[3],
                    (freq - g.grid[4]) / g.grid[5],
                );
                let db = 10. * (power / max).log10();
                if let Some(c) = scale.map(db) {
                    image.put_pixel(x, y, image::Rgba(c));
                }
            }
        }
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 155.;
        f.raster_dpi = 140.;
        let sc = f.scale(scale.clone());
        let mut axes = Axes::new(
            [-1740., 1740.],
            ylim,
            "Projected along-Doppler distance (km)",
            "Projected branch distance (km)",
        );
        axes.xticks = vec![-1500., -1000., -500., 0., 500., 1000., 1500.];
        axes.yticks = if b == 0 {
            vec![0., 500., 1000., 1500.]
        } else {
            vec![-1500., -1000., -500., 0.]
        };
        let mut panel = Panel::new(Rect::new(26., 24., 180., 90.), axes);
        panel.push(Layer::Image(image));
        // Geographic graticules are scientific overlays, clipped to the visible branch.
        for latitude in [-60f64, -30., 0., 30., 60.] {
            let mut line = vec![];
            for k in 0..=720 {
                let lon = (-180. + k as f64 * 0.5).to_radians();
                let lat = latitude.to_radians();
                let xyz = [
                    1737.4 * lat.cos() * lon.cos(),
                    1737.4 * lat.cos() * lon.sin(),
                    1737.4 * lat.sin(),
                ];
                let z = dot(xyz, g.u);
                let y = dot(xyz, g.north);
                if z >= 1737.4f64.powi(2) / g.d && (if b == 0 { y >= 0. } else { y <= 0. }) {
                    line.push([dot(xyz, g.ed), y]);
                } else if !line.is_empty() {
                    let mut l = Line::new(std::mem::take(&mut line), "#888888");
                    l.width_pt = 0.3;
                    panel.push(Layer::Line(l));
                }
            }
            if !line.is_empty() {
                let mut l = Line::new(line, "#888888");
                l.width_pt = 0.3;
                panel.push(Layer::Line(l));
            }
        }
        f.panels.push(panel);
        let mut bar = Colorbar::new(Rect::new(26., 132., 180., 2.), sc, label, ticks.clone());
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.labels.push(Label::new(
            if normalized {
                "Empirical angle/area correction; predicted signal/noise >= 3; spherical surface"
            } else {
                "Spherical surface; no terrain correction or north–south ambiguity inversion"
            },
            110.,
            151.,
        ));
        f.heading(
            format!(
                "{hemisphere} branch: {}",
                if normalized {
                    "scattering-normalized contrast"
                } else {
                    "twenty-minute backprojection"
                }
            ),
            Some("2026-11-27 19:20–19:40 UTC; 1 km nominal range response"),
        )?;
        f.save(dir.join(format!(
            "{name}-{}.png",
            if normalized { "normalized" } else { "disk" }
        )))?;
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 220.;
        f.height_mm = 200.;
        f.raster_dpi = 120.;
        let sc = f.scale(scale.clone());
        let mut panel = Panel::new(
            Rect::new(26., 24., 180., 140.),
            Axes::new(
                [-6., 6.],
                [-1737., -4.],
                "Midpoint relative Doppler (Hz)",
                "Range relative to Moon centre (km)",
            ),
        );
        panel.push(Layer::Pcolormesh(Field::new(
            (0..=nf).map(|i| -6.0025 + i as f64 * 0.005).collect(),
            (0..=nr).map(|i| -1737.5 + i as f64).collect(),
            data.iter().map(|v| 10. * (v / max).log10()).collect(),
            sc,
        )?));
        f.panels.push(panel);
        let mut bar = Colorbar::new(Rect::new(26., 181., 180., 2.), sc, label, ticks.clone());
        bar.horizontal = true;
        f.colorbars.push(bar);
        f.heading(
            format!(
                "{hemisphere} branch: {}",
                if normalized {
                    "normalized range–Doppler contrast"
                } else {
                    "range–Doppler backprojection"
                }
            ),
            Some("19:20–19:40 UTC; point-specific range and phase correction"),
        )?;
        f.save(dir.join(format!(
            "{name}-{}.png",
            if normalized {
                "normalized-rd"
            } else {
                "range-doppler"
            }
        )))?;
    }
    responses(&dir)?;
    Ok(())
}
