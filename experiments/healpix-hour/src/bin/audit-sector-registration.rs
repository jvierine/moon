//! Compare the old geometric coordinates with two-way delay and phase registration.
use anyhow::Result;
use lunar_sar::{cheby, frame::Frame, read_vec, spice::*, LIGHT};
use std::path::Path;

fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let root = Path::new(&args[1]);
    let geometry = hdf5::File::open(root.join("geometry-rust.h5"))?;
    let times = read_vec(&geometry, "utc_s")?;
    let near = read_vec(&geometry, "near_delay_s")?;
    let h = hdf5::File::open(root.join("sector-states.h5"))?;
    let states = read_vec(&h, "frames")?;
    let mids = read_vec(&h, "mid_frames")?;
    let rates = read_vec(&h, "view_velocity")?;
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?
        .timestamp_micros() as f64
        * 1e-6;
    let mut range_error = Vec::new();
    let mut fd_error = Vec::new();
    const R: f64 = 1737.4;
    for window in 0..24 {
        let t = start + window as f64 * 600. + 300.;
        let k = times
            .partition_point(|x| *x <= t)
            .saturating_sub(2)
            .min(times.len() - 4);
        let lead: f64 = (0..4)
            .map(|i| {
                near[k + i]
                    * (0..4)
                        .filter(|&j| j != i)
                        .map(|j| (t - times[k + j]) / (times[k + i] - times[k + j]))
                        .product::<f64>()
            })
            .sum();
        let m = Frame {
            data: mids[window * 36..(window + 1) * 36].try_into().unwrap(),
        };
        let nodes: Vec<_> = states[window * 468..(window + 1) * 468]
            .chunks_exact(36)
            .map(|v| Frame {
                data: v.try_into().unwrap(),
            })
            .collect();
        let view = m.view();
        let d = norm(view);
        let u = unit(view);
        let rate: V = rates[window * 3..window * 3 + 3].try_into().unwrap();
        let e = unit(rate);
        let n = unit([
            u[1] * e[2] - u[2] * e[1],
            u[2] * e[0] - u[0] * e[2],
            u[0] * e[1] - u[1] * e[0],
        ]);
        for sector in 0..18 {
            let q0 = -0.9 + 1.8 * sector as f64 / 17.;
            for range in [50., 250., 600., 1000., 1400., 1650.] {
                let slant = d - R + range;
                let mu = ((d - slant) * (d + slant) + R * R) / (2. * d * R);
                let rho = (1. - mu * mu).sqrt();
                let span = 2. * 440e6 / LIGHT * d * R / slant * norm(rate) * rho;
                for sign in [-1., 1.] {
                    let point = |q: f64| {
                        mul(
                            add(
                                mul(u, mu),
                                mul(add(mul(e, q), mul(n, sign * (1. - q * q).sqrt())), rho),
                            ),
                            R,
                        )
                    };
                    let focus = point(q0);
                    for offset in [-0.05, 0., 0.05] {
                        let p = point(q0 + offset);
                        let c = cheby::fit(
                            &nodes
                                .iter()
                                .map(|node| node.delay(p) - node.delay(focus))
                                .collect::<Vec<_>>(),
                        );
                        let exact = -440e6
                            * (cheby::eval(&c, 1. / 300.) - cheby::eval(&c, -1. / 300.))
                            / 2.;
                        fd_error.push((exact - offset * span).abs());
                        range_error.push(((m.delay(p) - lead) * LIGHT / 2. - range).abs());
                    }
                }
            }
        }
    }
    for (name, mut v) in [
        ("range offset (km)", range_error),
        ("Doppler offset (Hz)", fd_error),
    ] {
        v.sort_by(f64::total_cmp);
        println!(
            "{name}: N={}, median={:.8}, p95={:.8}, max={:.8}",
            v.len(),
            v[v.len() / 2],
            v[v.len() * 95 / 100],
            v[v.len() - 1]
        );
    }
    Ok(())
}
