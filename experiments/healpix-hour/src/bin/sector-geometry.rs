use anyhow::Result;
use lunar_sar::{cheby::*, frame::Frame, spice::*, *};
use std::path::Path;
fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let s = Spice::new(
        "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",
        &p.join("kernels"),
        "de442s.bsp",
    )?;
    let fraction: f64 = a.get(2).map(|s| s.parse().unwrap()).unwrap_or(-0.8);
    let first = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?
        .timestamp_micros() as f64
        * 1e-6;
    let mut coefficients = vec![];
    let mut xyzs = vec![];
    let mut maximum_phase_error = 0f64;
    for frame in 0..24 {
        let mid = first + frame as f64 * 600. + 300.;
        let et = s.et(mid)?;
        let fm = Frame::prepare(&s, et)?;
        let view = fm.view();
        let d = norm(view);
        let u = unit(view);
        let e = unit(sub(
            unit(Frame::prepare(&s, et + 1.)?.view()),
            unit(Frame::prepare(&s, et - 1.)?.view()),
        ));
        let mut n = unit(cross(u, e));
        if n[2] < 0. {
            n = mul(n, -1.);
        }
        let r = d - 1737.4 + 1000.;
        let mu = ((d - r) * (d + r) + 1737.4f64.powi(2)) / (2. * d * 1737.4);
        for sign in [1., -1.] {
            let v = mul(
                add(
                    mul(u, mu),
                    mul(
                        add(
                            mul(e, fraction),
                            mul(n, sign * (1. - fraction * fraction).sqrt()),
                        ),
                        (1. - mu * mu).sqrt(),
                    ),
                ),
                1737.4,
            );
            xyzs.extend(v);
            let y = nodes(13)
                .iter()
                .map(|x| Ok(Frame::prepare(&s, s.et(mid + x * 300.)?)?.delay(v)))
                .collect::<Result<Vec<_>>>()?;
            let cf = fit(&y);
            for q in [-0.97, -0.31, 0.27, 0.93] {
                let truth = Frame::prepare(&s, s.et(mid + q * 300.)?)?.delay(v);
                maximum_phase_error = maximum_phase_error
                    .max((eval(&cf, q) - truth).abs() * 440e6 * std::f64::consts::TAU);
            }
            coefficients.extend(cf);
        }
    }
    let h = hdf5::File::create(p.join(format!("sector-geometry-{fraction:.1}.h5")))?;
    save_vec(&h, "point_delay_coefficients", &coefficients)?;
    save_vec(&h, "focus_xyz_km", &xyzs)?;
    save_vec(&h, "sector_definition", &[fraction, 1000., 300., 0.5])?;
    text(&h,"model","DE442, DE440 lunar orientation; 1737.4km sphere. Two opposing Doppler hemisphere reference points at1000km behind near edge and -0.8 of annular Doppler extent. Thirteen delay coefficients over each600s aperture.")?;
    println!("Maximum sampled geometric interpolation phase error {maximum_phase_error:.6} rad");
    anyhow::ensure!(maximum_phase_error < 0.1, "geometric interpolation bound");
    Ok(())
}
