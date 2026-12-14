//! Inverse of the saved spherical strip coordinates, not terrain corrected.
use anyhow::Result;
use lunar_sar::{frame::Frame, spice::*, *};
use rustplotlib::*;
use std::path::Path;
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let root = Path::new(&args[1]);
    let frame: usize = args.get(2).map(|v| v.parse()).transpose()?.unwrap_or(12);
    let sector: usize = args.get(3).map(|v| v.parse()).transpose()?.unwrap_or(4);
    anyhow::ensure!(sector < 9);
    let mut stamp = String::new();
    let geom = hdf5::File::open(root.parent().unwrap().join("geometry-rust.h5"))?;
    let gt = read_vec(&geom, "utc_s")?;
    let gc = read_vec(&geom, "center_delay_s")?;
    let gn = read_vec(&geom, "near_delay_s")?;
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 256.;
    fig.height_mm = 144.;
    fig.raster_dpi = 381.;
    let limits = [23.246833672378347, 42.301504419513506];
    let scale = fig.scale(Scale::new(
        limits,
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    for (branch, name) in ["north", "south"].iter().enumerate() {
        let h = hdf5::File::open(if args.get(3).is_some() {
            root.join(format!("sector-{sector}/frame-{frame:03}-{name}.h5"))
        } else {
            root.join(format!("frame-{frame:03}-{name}.h5"))
        })?;
        let d = read_vec(&h, "focus_midpoint_state")?;
        let f = Frame {
            data: d.try_into().unwrap(),
        };
        let view = f.view();
        let dist = norm(view);
        let u = unit(view);
        let e = unit(read_vec(&h, "focus_view_rate")?.try_into().unwrap());
        let mut n = [
            u[1] * e[2] - u[2] * e[1],
            u[2] * e[0] - u[0] * e[2],
            u[0] * e[1] - u[1] * e[0],
        ];
        if n[2] < 0. {
            n = mul(n, -1.);
        }
        n = unit(n);
        let times = read_vec(&h, "utc_extent_s")?;
        let utc = |v: f64| chrono::DateTime::from_timestamp(v.round() as i64, 0).unwrap();
        stamp = format!(
            "{}–{} UTC",
            utc(times[0]).format("%Y-%m-%d %H:%M:%S"),
            utc(times[1]).format("%H:%M:%S")
        );
        let t = (times[0] + times[1]) * 0.5;
        let k = gt
            .partition_point(|v| *v < t)
            .saturating_sub(1)
            .min(gt.len() - 2);
        let w = (t - gt[k]) / (gt[k + 1] - gt[k]);
        let dgeo = (gc[k] * (1. - w) + gc[k + 1] * w) * LIGHT / 2.;
        let lead = (gn[k] * (1. - w) + gn[k + 1] * w) * LIGHT / 2.;
        let q0 = read_vec(&h, "focus_fraction_and_hemisphere")?[0];
        let data = read_vec(&h, "signed_power_density_over_reference_noise")?;
        let lon0 = 0.;
        let nx = 800;
        let ny = 720;
        let lon: Vec<_> = (0..=nx)
            .map(|j| lon0 - 100. + 200. * j as f64 / nx as f64)
            .collect();
        let lat: Vec<_> = (0..=ny)
            .map(|i| -90. + 180. * i as f64 / ny as f64)
            .collect();
        let mut signed = vec![f64::NAN; nx * ny];
        let mut colors = vec![limits[0]; nx * ny];
        let mut mask = vec![0u8; nx * ny];
        for i in 0..ny {
            for j in 0..nx {
                let la = ((lat[i] + lat[i + 1]) * 0.5).to_radians();
                let lo = ((lon[j] + lon[j + 1]) * 0.5).to_radians();
                let p = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
                let mu = dot(p, u);
                if mu <= 1737.4 / dist || dot(p, n) * (if branch == 0 { 1. } else { -1. }) < 0. {
                    continue;
                }
                let q = dot(p, e) / (1. - mu * mu).max(1e-20).sqrt();
                let x = (q - q0 + 0.13) / 0.26 * 257. - 0.5;
                let r = ((dgeo * dgeo + 1737.4f64.powi(2)) - 2. * dgeo * 1737.4 * mu).sqrt() - lead;
                let y = r;
                if x < 0. || x >= 256. || y < 0. || y >= 1782. {
                    continue;
                }
                let a = x.floor() as usize;
                let b = y.floor() as usize;
                let tx = x - a as f64;
                let ty = y - b as f64;
                let v = [
                    data[b * 257 + a],
                    data[b * 257 + a + 1],
                    data[(b + 1) * 257 + a],
                    data[(b + 1) * 257 + a + 1],
                ];
                if v.iter().any(|x| !x.is_finite()) {
                    continue;
                }
                let value = (1. - ty) * ((1. - tx) * v[0] + tx * v[1])
                    + ty * ((1. - tx) * v[2] + tx * v[3]);
                let k = i * nx + j;
                signed[k] = value;
                mask[k] = 1;
                if value > 0. {
                    colors[k] = 10. * value.log10();
                }
            }
        }
        if args.get(2).is_none() {
            let out = hdf5::File::create(root.join(format!("surface-{name}.h5")))?;
            save_vec(&out, "longitude_edges_deg_east", &lon)?;
            save_vec(&out, "latitude_edges_deg_north", &lat)?;
            out.new_dataset::<f64>()
                .shape((ny, nx))
                .deflate(4)
                .create("signed_power_density_over_reference_noise")?
                .write_raw(&signed)?;
            out.new_dataset::<u8>()
                .shape((ny, nx))
                .create("coverage_mask")?
                .write_raw(&mask)?;
            text(&out,"projection","Moon_ME east longitude, planetocentric latitude; inverse spherical range/q strip coordinates; no DEM; hemisphere ambiguity retained; linear power density interpolated")?;
        }
        let mut ax = Axes::new(
            [lon0 - 100., lon0 + 100.],
            [-90., 90.],
            "Lunar east longitude (deg)",
            if branch == 0 {
                "Lunar latitude (deg)"
            } else {
                ""
            },
        );
        ax.xticks = vec![-90., -45., 0., 45., 90.];
        ax.yticks = vec![-90., -45., 0., 45., 90.];
        if branch == 1 { ax.yticks.clear(); ax.show_y_axis = false; }
        let mut panel = Panel::new(Rect::new(16. + branch as f64 * 121., 10., 115., 103.5), ax);
        panel.push(Layer::Pcolormesh(Field::new(lon, lat, colors, scale)?));
        fig.panels.push(panel);
        fig.labels.push(Label::new(
            format!(
                "{} focus · Sector {}/9 (q={:+.3})",
                if branch == 0 { "North" } else { "South" },
                sector + 1,
                q0
            ),
            73.5 + branch as f64 * 121.,
            7.,
        ));
    }
    let mut bar = Colorbar::new(
        Rect::new(16., 124., 236., 2.),
        scale,
        format!("Excess power density / reference noise (dB)   ·   {stamp}"),
        vec![25., 30., 35., 40.],
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(root.join(if args.get(2).is_some() {
        format!(
            "frames/frame-{:03}.png",
            if args.get(3).is_some() {
                sector * 24 + frame
            } else {
                frame
            }
        )
    } else {
        "surface-paired.png".into()
    }))?;
    Ok(())
}
