use anyhow::{ensure, Result};
use lunar_sar::{cheby::*, frame::Frame, spice::Spice, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let g = hdf5::File::open(p.join("focused-globe-o7/geometry.h5"))?;
    let xyz = read_vec(&g, "surface_xyz_km")?;
    let cc = read_vec(&g, "centre_delay_coefficients")?;
    let pc = read_vec(&g, "point_delay_coefficients")?;
    let ex = read_vec(&g, "utc_extent_s")?;
    let mid = (ex[0] + ex[1]) * 0.5;
    let s = Spice::new(
        "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",
        &p.join("kernels"),
        "de442s.bsp",
    )?;
    let mut err = 0f64;
    for x in [-1., -0.75, -0.333, 0., 0.271, 0.75, 1.] {
        let f = Frame::prepare(&s, s.et(mid + x * 1800.)?)?;
        for j in (0..xyz.len() / 3).step_by(97) {
            let v: [f64; 3] = xyz[j * 3..j * 3 + 3].try_into().unwrap();
            let approx = eval(&cc, x) + eval(&pc[j * 13..j * 13 + 13], x);
            err = err.max((approx - f.delay(v)).abs() * 440e6 * std::f64::consts::TAU);
        }
    }
    println!("Full-disc sampled geometric interpolation error {err:.6} rad");
    ensure!(err < 0.15, "geometric interpolation error too large");
    Ok(())
}
