//! Figures for the coherent-integration-limit memo, from the coherence-limits product.
//!
//! plot-coherence-limits PRODUCT_H5 OUT_DIR
//! Writes track-tolerance.pdf and speckle-snr.pdf (with .include.tex) for figures/memo113/.
use anyhow::Result;
use rustplotlib::*;

fn rd(g: &hdf5::Group, k: &str) -> Result<Vec<f64>> {
    Ok(g.dataset(k)?.read_raw::<f64>()?)
}
fn loglog(xl: [f64; 2], yl: [f64; 2], x: &str, y: &str) -> Result<Axes> {
    let mut a = Axes::new(xl, yl, x, y);
    a.set_xscale(AxisScale::Log10)?;
    a.set_yscale(AxisScale::Log10)?;
    Ok(a)
}
fn hour_ticks(a: &mut Axes, v: &[f64]) {
    a.xticks = v.to_vec();
    a.xticklabels = Some(v.iter().map(|x| format!("{x}")).collect());
}
fn interp_log(x: &[f64], y: &[f64], at: f64) -> f64 {
    let i = x.partition_point(|v| *v <= at).clamp(1, x.len() - 1);
    let f = (at.ln() - x[i - 1].ln()) / (x[i].ln() - x[i - 1].ln());
    (y[i - 1].ln() * (1. - f) + y[i].ln() * f).exp()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let out = std::path::Path::new(&a[2]);
    std::fs::create_dir_all(out)?;
    let g = h.group("geometry")?;
    let m = h.group("monte_carlo")?;
    let layout = ArticleLayout::new(179.32, 10.)?;
    let grey = "#888888";

    // ---- Figure 1: track and height tolerance ----
    let mut f = layout.figure(1., 66.)?;
    let t = rd(&g, "utc_unix_s")?;
    let along = rd(&g, "track_along_rad")?;
    let across = rd(&g, "track_across_rad")?;
    let mid = rd(&g, "mid_utc_unix_s")?[0];
    let mut ax = Axes::new([-9., 18.], [-9., 1.], "Along-track angle (mrad)", "Across-track angle (mrad)");
    ax.xticks = vec![-5., 0., 5., 10., 15.];
    ax.yticks = vec![-8., -4., 0.];
    let mut pa = Panel::new(Rect::new(19., 8., 66., 44.), ax);
    let mut gc = Line::new(vec![[-9., 0.], [18., 0.]], grey);
    gc.width_pt = 0.6;
    gc.dash = Some("2 1.5".into());
    pa.push(Layer::Line(gc));
    let pts = |sel: &dyn Fn(f64) -> bool| -> Vec<[f64; 2]> {
        t.iter().zip(along.iter().zip(&across)).filter(|(tt, _)| sel(**tt)).map(|(_, (x, y))| [x * 1e3, y * 1e3]).collect()
    };
    let mut full = Line::new(pts(&|_| true), "#333333");
    full.width_pt = 0.7;
    pa.push(Layer::Line(full));
    let obs = Line::series(pts(&|tt| (tt - mid).abs() <= 2. * 3600.), 0);
    pa.push(Layer::Line(obs));
    let hours: Vec<[f64; 2]> = t.iter().zip(along.iter().zip(&across)).filter(|(tt, _)| (*tt % 3600.).abs() < 1e-6).map(|(_, (x, y))| [x * 1e3, y * 1e3]).collect();
    pa.markers(&mut f, &hours, &MarkerStyle { shape: MarkerShape::Circle, size_pt: 3.0, color: [0.2, 0.2, 0.2] })?;
    let first_hour = (t[0] / 3600.).ceil() * 3600.;
    let ut = |s: f64| ((s / 3600.).round() as i64).rem_euclid(24);
    pa.label_at(format!("{:02} UT", ut(first_hour)), [hours[0][0] + 0.8, hours[0][1] - 1.3]);
    let last = *hours.last().unwrap();
    pa.label_at(format!("{:02} UT", ut(first_hour + 3600. * (hours.len() - 1) as f64)), [last[0] - 3.2, last[1] - 0.2]);
    pa.label_at("(a)", [16.5, 0.5]);
    f.panels.push(pa);

    let looks = rd(&g, "look_hours")?;
    let tol = rd(&g, "height_1rad_m")?;
    let tol_axis = rd(&g, "height_1rad_fixed_axis_m")?;
    let ns = rd(&g, "site_lat_deg")?.len();
    let mut ax = loglog([0.1, 10.], [10., 1e9], "Coherent aperture length (h)", "Height error for 1 rad (m)")?;
    hour_ticks(&mut ax, &[0.1, 0.3, 1., 3., 10.]);
    ax.yticks = vec![10., 1e3, 1e5, 1e7, 1e9];
    ax.yticklabels = Some(vec!["$10^1$".into(), "$10^3$".into(), "$10^5$".into(), "$10^7$".into(), "$10^9$".into()]);
    let mut pb = Panel::new(Rect::new(111., 8., 66., 44.), ax);
    let col = |v: &[f64], j: usize| -> Vec<[f64; 2]> { looks.iter().enumerate().map(|(i, l)| [*l, v[i * ns + j]]).collect() };
    let mut axis_line = Line::new(col(&tol_axis, 1), grey);
    axis_line.width_pt = 0.9;
    axis_line.dash = Some("0.8 1.0".into());
    pb.push(Layer::Line(axis_line));
    pb.push(Layer::Line(Line::series(col(&tol, 0), 1)));
    pb.push(Layer::Line(Line::series(col(&tol, 1), 0)));
    { let l = pb.label_at("Pythagoras, fixed axis", [0.42, 2.5e7]); l.color = "#555555".into(); l.rotation = 18.; }
    { let l = pb.label_at("Sub-radar point", [2.3, 8e4]); l.color = LineStyle::for_series(1).color; l.rotation = 18.; }
    { let l = pb.label_at("Pythagoras", [0.3, 9e4]); l.color = LineStyle::for_series(0).color; l.rotation = 18.; }
    pb.label_at("(b)", [7.5, 2e8]);
    f.panels.push(pb);
    f.save_for_article(out.join("track-tolerance.pdf"), "figures/memo113/track-tolerance.pdf")?;

    // ---- Figure 2: speckle coherence, SNR and backscatter error ----
    let omega = {
        let r = rd(&g, "rate_rad_per_s")?;
        let i = t.iter().position(|v| *v >= mid).unwrap();
        r[i] * 3600.
    }; // rad per hour at mid-time
    let mut f = layout.figure(1., 66.)?;
    let dth = rd(&m, "aspect_change_rad")?;
    let mut ax = Axes::new([0., 2.4], [0., 1.05], "Aspect change (h)", "Coherence");
    ax.xticks = vec![0., 0.5, 1., 1.5, 2.];
    ax.yticks = vec![0., 0.5, 1.];
    let mut pa = Panel::new(Rect::new(15., 8., 43., 44.), ax);
    for (k, l) in [125, 500].iter().enumerate() {
        let th = rd(&m, &format!("coherence_theory_L{l}m"))?;
        let mc = rd(&m, &format!("coherence_L{l}m"))?;
        let line = Line::series(dth.iter().zip(&th).map(|(d, v)| [d / omega, *v]).collect(), k);
        pa.push(Layer::Line(line));
        let c = LineStyle::for_series(k).color;
        let rgb = [0, 1, 2].map(|i| u8::from_str_radix(&c[1 + 2 * i..3 + 2 * i], 16).unwrap() as f64 / 255.);
        let p: Vec<[f64; 2]> = dth.iter().zip(&mc).step_by(4).map(|(d, v)| [d / omega, *v]).collect();
        pa.markers(&mut f, &p, &MarkerStyle { shape: MarkerShape::Circle, size_pt: 2.4, color: rgb })?;
    }
    pa.label_at("$L=125$\\,m", [1.45, 0.72]).color = LineStyle::for_series(0).color;
    pa.label_at("$L=500$\\,m", [1.6, 0.45]).color = LineStyle::for_series(1).color;
    pa.label_at("(a)", [2.2, 0.95]);
    f.panels.push(pa);

    let ap: Vec<f64> = rd(&m, "aperture_angle_rad")?.iter().map(|v| v / omega).collect();
    let norm = |v: Vec<f64>| -> Vec<[f64; 2]> {
        let r = interp_log(&ap, &v, 1.);
        ap.iter().zip(&v).map(|(x, y)| [*x, y / r]).collect()
    };
    let mut ax = loglog([0.03, 7.], [0.01, 100.], "Coherent aperture length (h)", "SNR relative to 1 h")?;
    hour_ticks(&mut ax, &[0.1, 1.]);
    let mut pb = Panel::new(Rect::new(75., 8., 43., 44.), ax);
    pb.push(Layer::Line(Line::series(norm(rd(&m, "snr_point")?), 0)));
    pb.push(Layer::Line(Line::series(norm(rd(&m, "snr_125m_cell_coherent")?), 1)));
    pb.push(Layer::Line(Line::series(norm(rd(&m, "snr_native_resolution")?), 2)));
    pb.label_at("Point target", [1.6, 7.]).color = LineStyle::for_series(0).color;
    pb.label_at("125\\,m cell", [0.45, 0.07]).color = LineStyle::for_series(1).color;
    pb.label_at("Resolution cell", [0.13, 2.3]).color = LineStyle::for_series(2).color;
    pb.label_at("(b)", [0.045, 40.]);
    f.panels.push(pb);

    let mut ax = Axes::new([0.03, 7.], [0., 2.5], "Coherent aperture length (h)", "Relative error of $\\sigma^0$");
    ax.set_xscale(AxisScale::Log10)?;
    hour_ticks(&mut ax, &[0.1, 1.]);
    ax.yticks = vec![0., 1., 2.];
    let mut pc = Panel::new(Rect::new(135., 8., 43., 44.), ax);
    let snr_c = rd(&m, "snr_125m_cell_coherent")?;
    pc.push(Layer::Line(Line::series(ap.iter().zip(&snr_c).map(|(x, s)| [*x, 1. + 1. / s]).collect(), 0)));
    pc.push(Layer::Line(Line::series(ap.iter().zip(rd(&m, "relative_error_125m_looks_theory")?).map(|(x, s)| [*x, s]).collect(), 1)));
    for (k, name) in [(0, "relative_error_125m_coherent"), (1, "relative_error_125m_looks")] {
        let c = LineStyle::for_series(k).color;
        let rgb = [0, 1, 2].map(|i| u8::from_str_radix(&c[1 + 2 * i..3 + 2 * i], 16).unwrap() as f64 / 255.);
        let p: Vec<[f64; 2]> = ap.iter().zip(rd(&m, name)?).filter(|(x, _)| **x > 0.1).map(|(x, y)| [*x, y]).collect();
        pc.markers(&mut f, &p, &MarkerStyle { shape: MarkerShape::Circle, size_pt: 2.4, color: rgb })?;
    }
    pc.label_at("Coherent cell", [1.6, 2.0]).color = LineStyle::for_series(0).color;
    pc.label_at("Sub-aperture looks", [0.7, 0.25]).color = LineStyle::for_series(1).color;
    pc.label_at("(c)", [0.036, 0.15]);
    f.panels.push(pc);
    f.save_for_article(out.join("speckle-snr.pdf"), "figures/memo113/speckle-snr.pdf")?;
    Ok(())
}
