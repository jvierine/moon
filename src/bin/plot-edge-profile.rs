//! Plot measured and model leading-edge power profiles from a leading-edge product.
//!
//! plot-edge-profile EDGE_H5 OUTPUT HH:MM...
//! One panel per requested bin: the measured mean power (floor removed, divided by the fitted
//! amplitude), and the LOLA model shifted by the fitted delay error, against delay relative to
//! the predicted sphere sub-radar delay. Both are scaled to the model peak.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, stamp};
use rustplotlib::*;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: plot-edge-profile EDGE_H5 OUTPUT HH:MM...");
    let h = hdf5::File::open(&a[1])?;
    let utc = read_vec(&h, "utc_s")?;
    let shift = read_vec(&h, "delay_error_s")?;
    let amp = read_vec(&h, "amplitude")?;
    let floor = read_vec(&h, "floor")?;
    let tau = read_vec(&h, "profile_delay_s")?;
    let nf = tau.len();
    let me = h.dataset("measured_profile")?.read_raw::<f64>()?;
    let mo = h.dataset("model_profile")?.read_raw::<f64>()?;
    let dx = tau[1] - tau[0];
    let x = [-5., 30.];
    let n = a.len() - 3;
    let w = 150. / n as f64;
    let mut f = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 10. });
    f.width_mm = 170.;
    f.height_mm = 72.;
    for (i, hm) in a[3..].iter().enumerate() {
        let b = utc.iter().position(|&u| stamp(u)[11..16] == *hm).ok_or_else(|| anyhow::anyhow!("no bin at {hm}"))?;
        let s = shift[b];
        let peak = mo[b * nf..(b + 1) * nf].iter().cloned().fold(0., f64::max);
        let meas: Vec<[f64; 2]> = (0..nf)
            .filter(|&k| (x[0]..=x[1]).contains(&(tau[k] * 1e6)))
            .map(|k| [tau[k] * 1e6, (me[b * nf + k] - floor[b]) / amp[b] / peak])
            .collect();
        let model: Vec<[f64; 2]> = (0..nf)
            .filter_map(|k| {
                let t = tau[k] + s;
                let q = (tau[k] - tau[0]) / dx;
                (x[0]..=x[1]).contains(&(t * 1e6)).then(|| [t * 1e6, mo[b * nf + q as usize] / peak])
            })
            .collect();
        let hi = meas.iter().chain(&model).map(|p| p[1]).fold(0., f64::max) * 1.08;
        let lo = meas.iter().chain(&model).map(|p| p[1]).fold(0., f64::min) - 0.03 * hi;
        let ylabel = if i == 0 { "Relative power" } else { "" };
        let mut ax = Axes::new(x, [lo, hi], "Delay after predicted sphere echo (us)", ylabel);
        ax.xticks = vec![0., 10., 20., 30.];
        let mut p = Panel::new(Rect::new(18. + i as f64 * w, 16., w - 14., 40.), ax);
        p.plot(meas, "Measured");
        p.plot(model, "LOLA model");
        p.legend.as_mut().unwrap().position = LegendPosition::OutsideAboveCenter;
        p.labels.push(Label::new(format!("({}) {} UT", (b'a' + i as u8) as char, hm), 18. + i as f64 * w, 12.));
        f.panels.push(p);
    }
    f.save(&a[2])?;
    Ok(())
}
