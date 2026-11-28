// Numerical geometry illustration for the proposed lunar HEALPix product.
use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let p = Path::new(&args[1]);
    let out = Path::new(&args[2]);
    let h = hdf5::File::open(p.join("healpix/frames.h5"))?;
    let u = read_vec(&h, "mid_view_unit")?;
    let du = read_vec(&h, "mid_view_velocity")?;
    let e0 = [-u[1], u[0], 0.];
    let en = (e0[0] * e0[0] + e0[1] * e0[1]).sqrt();
    let e = e0.map(|v| v / en);
    let n = [
        u[1] * e[2] - u[2] * e[1],
        u[2] * e[0] - u[0] * e[2],
        u[0] * e[1] - u[1] * e[0],
    ];
    let m = 301;
    let mut z = vec![];
    for iy in 0..m {
        let y = -1.02 + (iy as f64 + 0.5) * 2.04 / m as f64;
        for ix in 0..m {
            let x = -1.02 + (ix as f64 + 0.5) * 2.04 / m as f64;
            if x * x + y * y >= 1. {
                z.push(f64::NAN);
                continue;
            }
            let q = (1. - x * x - y * y).sqrt();
            let v = [0, 1, 2].map(|k| e[k] * x + n[k] * y + u[k] * q);
            let dot: f64 = (0..3).map(|k| v[k] * du[k]).sum();
            let grad = (du.iter().map(|v| v * v).sum::<f64>() - dot * dot)
                .max(0.)
                .sqrt()
                * 2.
                * 440e6
                / 299792.458;
            let res = 0.0004 / grad;
            z.push(res.log10());
        }
    }
    let mut f = Figure::new(IntendedUse::ArticleWide);
    f.width_mm = 175.;
    f.height_mm = 172.;
    let sc = f.scale(Scale::new(
        [-1.5, 1.5],
        Normalization::Linear,
        ColorMap::sequential(),
    )?);
    let mut panel = Panel::new(
        Rect::new(25., 8., 132., 132.),
        Axes::new(
            [-1.02, 1.02],
            [-1.02, 1.02],
            "Projected east (lunar radii)",
            "Projected north (lunar radii)",
        ),
    );
    let edges: Vec<_> = (0..=m)
        .map(|i| -1.02 + i as f64 * 2.04 / m as f64)
        .collect();
    panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges, z, sc)?));
    f.panels.push(panel);
    let mut bar = Colorbar::new(
        Rect::new(25., 153., 132., 2.),
        sc,
        "Log10 local Doppler resolution (km)",
        vec![-1.5, -1., -0.5, 0., 0.5, 1., 1.5],
    );
    bar.horizontal = true;
    f.colorbars.push(bar);
    f.save(out)?;
    Ok(())
}
