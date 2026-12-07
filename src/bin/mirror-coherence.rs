//! How well a long coherent aperture separates a surface point from its north-south mirror point.
//!
//! mirror-coherence SECTOR_STATES_H5 OUT_H5 [--png OUT_PNG] [--pixels N]
//!
//! In range-Doppler mapping, surface point x and its reflection m = x - 2 (x . w) w across the
//! Doppler-equator plane (w the unit apparent rotation axis) have the same delay and Doppler at
//! one instant. Focusing at x over a look applies the phase history of x; a point scatterer at the
//! look-centre mirror point m0 then adds to the focused value with the normalised coherence
//!   c = | sum_t h(t) exp(i (4 pi / lambda) R u(t) . (x - m0)) | / sum_t h(t), lambda at the experiment carrier,
//! u(t) the Moon-fixed unit line of sight, h a Hann window, R the mean lunar radius (sphere). c^2
//! is the peak power of the leaked point response relative to the point's own focused power.
//! The phase difference and its rate vanish at the look centre and grow as w turns, so c depends
//! on the turning of the Doppler-equator plane during the look and on the distance |x - m0|.
//! For each pixel of the disk seen from the radar at mid-night (orthographic, lunar north up,
//! lunar east to the right, km) the tool writes c^2 in dB for the whole-night Hann look, the
//! middle 2 h and 30 min looks (NaN where the night is shorter), and the length of the path that the mirror point m(t) sweeps during the night.
//! Note that coherence does not remove the mirror energy of a distributed surface: it spreads it
//! along the mirror path instead of placing it at x.
use anyhow::{ensure, Result};
use lunar_sar::*;
use rustplotlib::*;

#[path = "hemi_support/geom.rs"]
mod geom;
use geom::*;

fn coherence(view: &[V], t0: usize, t1: usize, x: V, m0: V, lambda: f64) -> f64 {
    let k = 2. * std::f64::consts::TAU / lambda * R * 1e3;
    let n = t1 - t0;
    let (mut re, mut im, mut ws) = (0., 0., 0.);
    for (j, u) in view[t0..t1].iter().enumerate() {
        let h = 0.5 - 0.5 * (std::f64::consts::TAU * (j as f64 + 0.5) / n as f64).cos();
        let ph = k * dot(*u, [x[0] - m0[0], x[1] - m0[1], x[2] - m0[2]]);
        re += h * ph.cos();
        im += h * ph.sin();
        ws += h;
    }
    (re * re + im * im).sqrt() / ws
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 3, "usage: mirror-coherence SECTOR_STATES_H5 OUT_H5 [--png OUT_PNG] [--pixels N]");
    let opt = |k: &str| a.iter().position(|s| s == k).map(|i| a[i + 1].clone());
    let npx: usize = opt("--pixels").map(|s| s.parse()).transpose()?.unwrap_or(300);
    let view = View::open(&a[1])?;
    let exp = Experiment::open(std::path::Path::new(&a[1]).parent().unwrap_or(std::path::Path::new(".")))?;
    let lambda = LIGHT * 1e3 / exp.carrier_hz;
    let span = view.u.len() as f64 * 600.;
    let dt = 2.;
    let nt = (span / dt) as usize;
    let us: Vec<V> = (0..nt).map(|j| view.at((j as f64 + 0.5) * dt)).collect();
    let (tc, n2, n05) = (span / 2., (7200. / dt) as usize, (1800. / dt) as usize);
    let (wc, uc) = (view.axis(tc), view.at(tc));
    let turn = dot(view.axis(0.), view.axis(span)).clamp(-1., 1.).acos().to_degrees();
    println!("night {:.0} s; Doppler-equator plane turns {turn:.3} degrees", span);
    let en = unit([-uc[2] * uc[0], -uc[2] * uc[1], 1. - uc[2] * uc[2]]);
    let ee = cross(en, uc);
    let half = 1.02 * R;
    let px = 2. * half / npx as f64;
    let axis: Vec<f64> = (0..npx).map(|i| -half + (i as f64 + 0.5) * px).collect();
    let mut c4 = vec![f64::NAN; npx * npx];
    let mut c2 = vec![f64::NAN; npx * npx];
    let mut c05 = vec![f64::NAN; npx * npx];
    let mut track = vec![f64::NAN; npx * npx];
    let rows: Vec<usize> = (0..npx).collect();
    let nthreads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4);
    let results: Vec<Vec<(usize, f64, f64, f64, f64)>> = std::thread::scope(|s| {
        let hs: Vec<_> = rows
            .chunks(npx.div_ceil(nthreads))
            .map(|chunk| {
                let (us, axis, view) = (&us, &axis, &view);
                s.spawn(move || {
                    let mut out = vec![];
                    for &j in chunk {
                        for i in 0..npx {
                            let (e, n) = (axis[i] / R, axis[j] / R);
                            let rr = e * e + n * n;
                            if rr >= 1. {
                                continue;
                            }
                            let z = (1. - rr).sqrt();
                            let x: V = [0, 1, 2].map(|k| e * ee[k] + n * en[k] + z * uc[k]);
                            let m0 = reflect(x, wc);
                            let full = coherence(us, 0, nt, x, m0, lambda);
                            let mid = if n2 <= nt { coherence(us, nt / 2 - n2 / 2, nt / 2 + n2 / 2, x, m0, lambda) } else { f64::NAN };
                            let short = if n05 <= nt { coherence(us, nt / 2 - n05 / 2, nt / 2 + n05 / 2, x, m0, lambda) } else { f64::NAN };
                            let mut len = 0.;
                            let mut prev = reflect(x, view.axis(0.));
                            for k in 1..=48 {
                                let m = reflect(x, view.axis(k as f64 * span / 48.));
                                len += R * dot([m[0] - prev[0], m[1] - prev[1], m[2] - prev[2]], [m[0] - prev[0], m[1] - prev[1], m[2] - prev[2]]).sqrt();
                                prev = m;
                            }
                            out.push((j * npx + i, 20. * full.max(1e-6).log10(), 20. * mid.max(1e-6).log10(), 20. * short.max(1e-6).log10(), len));
                        }
                    }
                    out
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for (k, f, m, q, l) in results.into_iter().flatten() {
        c4[k] = f;
        c2[k] = m;
        c05[k] = q;
        track[k] = l;
    }
    let o = hdf5::File::create(&a[2])?;
    save_vec(&o, "disk_axis_km", &axis)?;
    save_vec(&o, "mirror_point_gain_full_db", &c4)?;
    save_vec(&o, "mirror_point_gain_2h_db", &c2)?;
    save_vec(&o, "mirror_point_gain_30min_db", &c05)?;
    save_vec(&o, "mirror_path_length_km", &track)?;
    save_vec(&o, "doppler_equator_axis_mid", &wc)?;
    save_vec(&o, "line_of_sight_mid", &uc)?;
    text(&o, "processing", "Disk pixels (orthographic at mid-night, lunar north up, lunar east right, km, row-major north index). mirror_point_gain_*_db: 20 log10 of the Hann-weighted coherence of the look-centre north-south mirror point with the focusing phase history of the pixel, sphere of radius 1737.4 km, at the experiment carrier; full is the whole night, 2h the middle 2 h, 30min the middle 30 min. mirror_path_length_km: path swept by the instantaneous mirror point during the night.")?;
    if let Some(png) = opt("--png") {
        let mut fig = Figure::new(IntendedUse::Custom { width_mm: 250., font_pt: 9. });
        fig.width_mm = 250.;
        fig.height_mm = 94.;
        fig.raster_dpi = 200.;
        let edges: Vec<f64> = (0..=npx).map(|i| -half + i as f64 * px).collect();
        let fields: [(&Vec<f64>, [f64; 2], &str); 4] = [
            (&c05, [-40., 0.], "Mirror-point gain, 30 min look (dB)"),
            (&c2, [-40., 0.], "Mirror-point gain, 2 h look (dB)"),
            (&c4, [-40., 0.], "Mirror-point gain, whole night (dB)"),
            (&track, [0., 2000.], "Mirror path, whole night (km)"),
        ];
        for (p, (v, lim, label)) in fields.iter().enumerate() {
            let sc = fig.scale(Scale::new(*lim, Normalization::Linear, power_colormap())?);
            let shown: Vec<f64> = v.iter().map(|x| if x.is_finite() { x.clamp(lim[0], lim[1]) } else { f64::NAN }).collect();
            let mut ax = Axes::new([-half, half], [-half, half], "Lunar east (km)", if p == 0 { "Lunar north (km)" } else { "" });
            ax.xticks = vec![-1000., 0., 1000.];
            ax.yticks = if p == 0 { vec![-1000., 0., 1000.] } else { vec![] };
            let x0 = 14. + p as f64 * 59.;
            let mut panel = Panel::new(Rect::new(x0, 8., 52., 52.), ax);
            panel.push(Layer::Pcolormesh(Field::new(edges.clone(), edges.clone(), shown, sc)?));
            fig.panels.push(panel);
            let ticks = (0..=4).map(|k| lim[0] + k as f64 * (lim[1] - lim[0]) / 4.).collect();
            let mut bar = Colorbar::new(Rect::new(x0 + 3., 76., 46., 2.), sc, label.to_string(), ticks);
            bar.horizontal = true;
            fig.colorbars.push(bar);
        }
        fig.save(&png)?;
    }
    Ok(())
}
