//! Plot the per-site, per-look Doppler corrections measured by LROC registration together with
//! the smooth curve fitted by `map-drift fit-lroc`.
//!
//! plot-lroc-doppler OUTPUT PHASE_H5 PATCH_H5=SHIFTS_H5... [--min-ncc R] [--max-shift-km S]
//!
//! Each marker is one site and look: the added Doppler that cancels the LROC-registered Doppler
//! error, rate * shift_cross / (2 pi), for looks that pass the same registration cut as the fit.
//! The line is the fitted correction at the look centres (look_added_doppler_hz in PHASE_H5).
//! The lower panel counts the sites that pass the cut in each look.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let mut take = |flag: &str| a.iter().position(|v| v == flag).map(|i| a.drain(i..i + 2).nth(1).unwrap());
    let min_ncc: f64 = take("--min-ncc").map(|s| s.parse()).transpose()?.unwrap_or(0.1);
    let max_km: f64 = take("--max-shift-km").map(|s| s.parse()).transpose()?.unwrap_or(f64::INFINITY);
    ensure!(a.len() >= 4, "usage: plot-lroc-doppler OUTPUT PHASE_H5 PATCH_H5=SHIFTS_H5... [--min-ncc R] [--max-shift-km S]");
    let ph = hdf5::File::open(&a[2])?;
    let fit_t = read_vec(&ph, "look_mid_utc_s")?;
    let fit_f = read_vec(&ph, "look_added_doppler_hz")?;
    let mut pts: Vec<[f64; 2]> = Vec::new();
    let mut count: Vec<usize> = Vec::new();
    let mut mid: Vec<f64> = Vec::new();
    for spec in &a[3..] {
        let (patch, shifts) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected PATCH=SHIFTS, got {spec}"))?;
        let p = hdf5::File::open(patch)?;
        let s = hdf5::File::open(shifts)?;
        let se = read_vec(&p, "utc_look_start_end_s")?;
        let m: Vec<f64> = se.chunks(2).map(|v| 0.5 * (v[0] + v[1])).collect();
        if mid.is_empty() {
            mid = m.clone();
            count = vec![0; m.len()];
        }
        ensure!(m.len() == mid.len(), "{patch}: different looks");
        let rate = read_vec(&p, "doppler_rate_rad_per_km_s")?;
        let (sc, ncc) = (read_vec(&s, "shift_cross_km")?, read_vec(&s, "peak_ncc")?);
        let (ee, nn) = (read_vec(&s, "shift_east_km")?, read_vec(&s, "shift_north_km")?);
        for k in 0..mid.len() {
            if ncc[k] >= min_ncc && ee[k].abs() < max_km && nn[k].abs() < max_km && sc[k].is_finite() {
                pts.push([mid[k], rate[k] * sc[k] / std::f64::consts::TAU]);
                count[k] += 1;
            }
        }
    }
    let day0 = (mid[0] / 86400.).floor() * 86400.;
    let hours = |t: f64| (t - day0) / 3600.;
    let (t0, t1) = (hours(mid[0]) - 0.1, hours(*mid.last().unwrap()) + 0.1);
    let fit: Vec<[f64; 2]> = fit_t.iter().zip(&fit_f).map(|(&t, &f)| [hours(t), f * 1e3]).collect();
    let (mut lo, mut hi) = (0f64, 0f64);
    for v in fit.iter().map(|p| p[1]) {
        lo = lo.min(v);
        hi = hi.max(v);
    }
    let (lo, hi) = ((lo - 12.).floor(), (hi + 12.).ceil());
    let (w, h) = (170., 120.);
    let mut f = Figure::new(IntendedUse::Custom { width_mm: w, font_pt: 9. });
    f.width_mm = w;
    f.height_mm = h;
    let ticks: Vec<f64> = ((t0.ceil() as i64)..=(t1.floor() as i64)).map(|v| v as f64).collect();
    let mut ax = Axes::new([t0, t1], [lo, hi], "", "Doppler correction (mHz)");
    ax.xticks = ticks.clone();
    let mut p = Panel::new(Rect::new(18., 16., w - 24., 62.), ax);
    let mut zero = Line::new(vec![[t0, 0.], [t1, 0.]], "#9a9a9a");
    zero.width_pt = 0.6;
    zero.dash = Some("1.5 1.5".into());
    p.push(Layer::Line(zero));
    let shown: Vec<[f64; 2]> = pts.iter().map(|q| [hours(q[0]), q[1] * 1e3]).filter(|q| q[1] > lo && q[1] < hi).collect();
    p.markers(&mut f, &shown, &MarkerStyle { shape: MarkerShape::Circle, size_pt: 1.6, color: [0.55, 0.55, 0.55] })?;
    p.plot(fit, "fitted correction (grey dots: single sites and looks)".to_string());
    if let Some(l) = p.legend.as_mut() {
        l.position = LegendPosition::OutsideAboveCenter;
    }
    f.panels.push(p);
    let nmax = *count.iter().max().unwrap_or(&1) as f64;
    let mut ax2 = Axes::new([t0, t1], [0., nmax + 1.], "Look centre (UT hours)", "Sites");
    ax2.xticks = ticks;
    let mut p2 = Panel::new(Rect::new(18., 86., w - 24., 24.), ax2);
    p2.plot(mid.iter().zip(&count).map(|(&t, &n)| [hours(t), n as f64]).collect(), "sites passing".to_string());
    p2.legend = None;
    f.panels.push(p2);
    f.save(&a[1])?;
    Ok(())
}
