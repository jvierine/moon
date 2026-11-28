use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, frame::Frame, spice::*, *};
use std::path::Path;
fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let s = Spice::new(
        "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",
        &p.join("kernels"),
        "de442s.bsp",
    )?;
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-27T19:00:00Z")?.timestamp() as f64;
    let mid = start + 1800.;
    let nd = nodes(13);
    let mut frames = vec![];
    let mut view = vec![];
    for q in &nd {
        let f = Frame::prepare(&s, s.et(mid + q * 1800.)?)?;
        view.extend(f.view());
        frames.extend(f.data);
    }
    let et = s.et(mid)?;
    let fm = Frame::prepare(&s, et)?;
    let u = unit(fm.view());
    let up = unit(Frame::prepare(&s, et + 1.)?.view());
    let um = unit(Frame::prepare(&s, et - 1.)?.view());
    let du = mul(sub(up, um), 0.5);
    let mut err = 0f64;
    for lat in [-75f64, -30., 0., 30., 75.] {
        for lon in [-120f64, -60., 0., 60., 120.] {
            let l = lat.to_radians();
            let b = lon.to_radians();
            let xyz = mul([l.cos() * b.cos(), l.cos() * b.sin(), l.sin()], 1737.4);
            let mut truth = s.surface(et, xyz)?;
            for _ in 0..4 {
                truth = s.surface(et + truth.rem_euclid(0.062), xyz)?;
            }
            err = err.max((fm.delay(xyz) - truth).abs() * 440e6 * 2. * std::f64::consts::PI);
        }
    }
    ensure!(err < 0.15, "state interpolation phase bound {err}");
    std::fs::create_dir_all(p.join("healpix"))?;
    let h = hdf5::File::create(p.join("healpix/frames.h5"))?;
    h.new_dataset::<f64>()
        .shape((13, 36))
        .create("frames")?
        .write_raw(&frames)?;
    save_vec(&h, "node_x", &nd)?;
    save_vec(&h, "view_nodes", &view)?;
    save_vec(&h, "mid_view_unit", &u)?;
    save_vec(&h, "mid_view_velocity", &du)?;
    save_vec(&h, "mid_frame", &fm.data)?;
    save_vec(&h, "utc_extent_s", &[start, start + 3600.])?;
    save_vec(&h, "numerical_validation_rad", &[err])?;
    text(&h,"frame","MOON_ME; east-positive longitude; sphere 1737.4 km; DE442 translations with DE440 lunar orientation")?;
    text(&h, "implementation", include_str!("prepare-healpix.rs"))?;
    text(&h, "state_model", include_str!("../frame.rs"))?;
    println!("HEALPix state nodes prepared; numerical two-way phase bound {err} rad");
    Ok(())
}
