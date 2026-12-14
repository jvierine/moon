//! Integrate one branch of a spherical surface over a finite delay-Doppler resolution cell.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, text, LIGHT};
use std::path::Path;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn norm(v: V) -> f64 {
    dot(v, v).sqrt()
}
fn unit(v: V) -> V {
    let n = norm(v);
    v.map(|x| x / n)
}
fn gradient(p: V, v: View) -> V {
    let station = |s: V| unit(minus(s, p.map(|x| R * x)));
    let (a, b) = (station(v.tx), station(v.rx));
    std::array::from_fn(|i| (a[i] + b[i]) / LIGHT)
}
// For orthogonal projected coordinates x,y on the unit disk, one branch contributes
// R² dx dy / sqrt(1-x²-y²). Integrate y exactly across its visible interval.
fn surface_integral(x: f64, y: f64, dx: f64, dy: f64, shear: f64) -> f64 {
    let a = (x - dx / 2.).clamp(-1., 1.).asin();
    let b = (x + dx / 2.).clamp(-1., 1.).asin();
    let mut sum = 0.;
    for k in 0..48 {
        let t = a + (b - a) * (k as f64 + 0.5) / 48.;
        let (u, c) = t.sin_cos();
        let v = y - shear * (u - x);
        let lo = ((v - dy / 2.) / c).clamp(-1., 1.);
        let hi = ((v + dy / 2.) / c).clamp(-1., 1.);
        sum += c * (hi.asin() - lo.asin());
    }
    R * R * sum * (b - a) / 48.
}
fn areas(p: V, a: View, b: View, separation: f64, duration: f64, fc: f64) -> (f64, f64, f64) {
    let ga = gradient(p, a);
    let gb = gradient(p, b);
    let g = std::array::from_fn(|i| 0.5 * (ga[i] + gb[i]));
    let u = unit(g);
    let f: V = std::array::from_fn(|i| fc * (gb[i] - ga[i]) / separation);
    let fu = dot(f, u);
    let ortho = minus(f, u.map(|v| fu * v));
    let v = unit(ortho);
    let x = dot(p, u);
    let y = dot(p, v);
    let w = (1. - x * x - y * y).max(0.).sqrt();
    let dx = (300000. * R * norm(g)).recip();
    let dy = 1.5 / (duration * R * norm(ortho));
    let finite = surface_integral(x, y, dx, dy, fu / norm(ortho));
    (R * w.asin(), R * R * dx * dy / w.max(1e-12), finite)
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 5,
        "fast-cell-area TRAINING DATA_ROOT WINDOWS OUTPUT"
    );
    let h = hdf5::File::open(&a[1])?;
    let rows = h
        .dataset("heldout_dwell_xy_measured_predicted_oc_sc_db")?
        .read_raw::<f64>()?;
    let st = hdf5::File::open(Path::new(&a[2]).join("root-20221018/sector-states.h5"))?;
    let all = views(&st)?;
    let fc = read_vec(&st, "carrier_hz")?[0];
    let mut dwells = vec![];
    for l in std::fs::read_to_string(&a[3])?.lines() {
        let w: Vec<_> = l.split_whitespace().collect();
        let t0 = w[1].parse::<f64>()?;
        let t1 = w[2].parse::<f64>()?;
        let mut v: Vec<_> = all.iter().filter(|v| v.0 >= t0 && v.0 <= t1).collect();
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (start, end) = (v[0], v.last().unwrap());
        dwells.push((start.1, end.1, end.0 - start.0, t1 - t0));
    }
    let mut result = vec![];
    let mut stats: Vec<Vec<f64>> = (0..4).map(|_| vec![]).collect();
    for row in rows.chunks_exact(7) {
        let d = row[0] as usize;
        if d >= dwells.len() {
            continue;
        }
        let (a, b, t, span) = dwells[d];
        let (x, y) = (row[1] * 32. + 16. - 2600., row[2] * 32. + 16. - 2600.);
        let p = pos(x, y);
        let (r, centre, finite) = areas(p, a, b, t, span, fc);
        if finite > 0. {
            let delta = 10. * (finite / centre).log10();
            let k = if r < 5. {
                0
            } else if r < 15. {
                1
            } else if r < 50. {
                2
            } else {
                3
            };
            stats[k].push(delta);
            result.extend([d as f64, x, y, r, centre, finite, delta]);
        }
    }
    for (k, v) in stats.iter_mut().enumerate() {
        v.sort_unstable_by(f64::total_cmp);
        println!("{} km {} pointings/blocks finite vs differential area P10 / median / P90 {:+.2} {:+.2} {:+.2} dB",["0–5","5–15","15–50","50+"][k],v.len(),v[v.len()/10],v[v.len()/2],v[v.len()*9/10]);
    }
    let h = hdf5::File::create_excl(&a[4])?;
    h.new_dataset::<f64>()
        .shape((result.len() / 7, 7))
        .chunk((4096, 7))
        .deflate(4)
        .create("dwell_x_y_fold_km_point_area_km2_finite_area_km2_ratio_db")?
        .write_raw(&result)?;
    text(&h,"method","One spherical branch, full finite projected cell, effective top-hat delay width 1/300 kHz, Doppler width 1.5/dwell length (Hann ENBW). Local finite-distance delay and Doppler gradients from the recorded geometry. Does not represent the full PSF or topographic layover.")?;
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn small_central_cell_has_projected_area() {
        let h = 1e-5;
        assert!((surface_integral(0., 0., h, h, 0.) / (R * R * h * h) - 1.).abs() < 1e-8);
    }
    #[test]
    fn full_projected_disk_integrates_to_one_hemisphere() {
        assert!(
            (surface_integral(0., 0., 2., 2., 0.) / (2. * std::f64::consts::PI * R * R) - 1.).abs()
                < 0.0003
        );
    }
    #[test]
    fn bin_straddling_fold_has_finite_surface_area() {
        let a = surface_integral(1., 0., 0.001, 0.001, 0.);
        assert!(a.is_finite() && a > R * R * 1e-6);
    }
}
