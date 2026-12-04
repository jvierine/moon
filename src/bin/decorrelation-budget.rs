//! Resolution and height tolerance against coherent aperture length, for the decorrelation memo.
//!
//! decorrelation-budget OUT_PDF OUT_H5 SITE=PRODUCT_H5...
//! Each PRODUCT_H5 is an fft-patch-looks product (look_seconds, fold_phase_rms_rad_at_10km). If it
//! is a point-target simulation (simulated_fine_power), the -3 dB widths of the simulated point
//! along the range axis and across it (the Doppler direction) are measured per look on the fine
//! grid. For every product the unmodelled height that leaves 1 rad rms of residual height-fold
//! phase within a look is 10 km / fold_phase_rms_rad_at_10km (the fold is linear in height).
//! Panel (a): cross-range and range widths against look length; panel (b): that height. Values
//! are means over looks. Writes the figure for the article (PDF plus .include.tex) and the plotted
//! numbers to OUT_H5.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

struct Row {
    site: String,
    look_h: f64,
    cross_m: Option<f64>,
    range_m: Option<f64>,
    height_1rad_m: f64,
}

/// -3 dB extents (m) of a point response along unit vector u and across it.
fn widths(p: &[f64], n: usize, d_km: f64, u: [f64; 2]) -> (f64, f64) {
    let m = p.iter().cloned().fold(f64::MIN, f64::max);
    let c = (n / 2) as f64;
    let (mut a0, mut a1, mut b0, mut b1) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for j in 0..n {
        for i in 0..n {
            if p[j * n + i] >= 0.5 * m {
                let (x, y) = ((i as f64 - c) * d_km, (j as f64 - c) * d_km);
                let (a, b) = (x * u[0] + y * u[1], -x * u[1] + y * u[0]);
                a0 = a0.min(a);
                a1 = a1.max(a);
                b0 = b0.min(b);
                b1 = b1.max(b);
            }
        }
    }
    (1e3 * (a1 - a0 + d_km), 1e3 * (b1 - b0 + d_km))
}

fn marker(p: &mut Panel, x: f64, y: f64, color: &str, filled: bool) {
    // Circle of about 1.1 mm on log-log axes: radius in decades per millimetre of the panel.
    let a = p.axes.as_ref().unwrap();
    let (dx, dy) = ((a.xlim[1] / a.xlim[0]).log10() / p.rect.width, (a.ylim[1] / a.ylim[0]).log10() / p.rect.height);
    let pts: Vec<[f64; 2]> = (0..=24).map(|k| {
        let t = std::f64::consts::TAU * k as f64 / 24.;
        [x * 10f64.powf(1.1 * dx * t.cos()), y * 10f64.powf(1.1 * dy * t.sin())]
    }).collect();
    let mut l = Line::new(pts, color);
    l.width_pt = 0.8;
    if filled {
        l.fill = Some(color.to_string());
    } else {
        l.fill = Some("#ffffff".into());
    }
    p.push(Layer::Line(l));
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 4, "usage: decorrelation-budget OUT_PDF OUT_H5 SITE=PRODUCT_H5...");
    let mut rows = Vec::new();
    for spec in &a[3..] {
        let (site, path) = spec.split_once('=').ok_or_else(|| anyhow::anyhow!("expected SITE=PATH"))?;
        let h = hdf5::File::open(path)?;
        let look_h = read_vec(&h, "look_seconds")?[0] / 3600.;
        let fold = read_vec(&h, "fold_phase_rms_rad_at_10km")?;
        let eps = fold.iter().sum::<f64>() / fold.len() as f64;
        let (mut cross_m, mut range_m) = (None, None);
        if let Ok(ds) = h.dataset("simulated_fine_power") {
            let s = ds.shape();
            let p = ds.read_raw::<f64>()?;
            let d = read_vec(&h, "simulated_fine_spacing_km")?[0];
            let ax = read_vec(&h, "range_axis_east_north")?;
            let (mut sr, mut sc) = (0., 0.);
            for l in 0..s[0] {
                let (e, nn) = (ax[2 * l], ax[2 * l + 1]);
                let r = (e * e + nn * nn).sqrt();
                let (wr, wc) = widths(&p[l * s[1] * s[2]..(l + 1) * s[1] * s[2]], s[1], d, [e / r, nn / r]);
                sr += wr;
                sc += wc;
            }
            range_m = Some(sr / s[0] as f64);
            cross_m = Some(sc / s[0] as f64);
        }
        println!(
            "{site}: look {look_h:.2} h, fold residual {eps:.2} rad at 10 km, 1 rad at {:.0} m{}",
            1e4 / eps,
            cross_m.map(|c| format!(", point response {:.0} m range x {c:.0} m cross-range", range_m.unwrap())).unwrap_or_default()
        );
        rows.push(Row { site: site.to_string(), look_h, cross_m, range_m, height_1rad_m: 1e4 / eps });
    }
    // Plotted numbers.
    let out = hdf5::File::create(&a[2])?;
    let col = |f: &dyn Fn(&Row) -> f64| -> Vec<f64> { rows.iter().map(f).collect() };
    out.new_dataset_builder().with_data(&col(&|r| r.look_h)).create("look_hours")?;
    out.new_dataset_builder().with_data(&col(&|r| r.cross_m.unwrap_or(f64::NAN))).create("cross_range_width_m")?;
    out.new_dataset_builder().with_data(&col(&|r| r.range_m.unwrap_or(f64::NAN))).create("range_width_m")?;
    out.new_dataset_builder().with_data(&col(&|r| r.height_1rad_m)).create("height_for_1_rad_m")?;
    let names = rows.iter().map(|r| r.site.clone()).collect::<Vec<_>>().join(",");
    out.new_attr::<hdf5::types::VarLenUnicode>().create("sites")?.write_scalar(&names.parse::<hdf5::types::VarLenUnicode>()?)?;
    out.new_attr::<hdf5::types::VarLenUnicode>().create("description")?.write_scalar(
        &"Means over looks: -3 dB widths of the simulated point response along the range axis and across it; unmodelled height giving 1 rad rms residual height-fold phase within a look (10 km / fold_phase_rms_rad_at_10km)."
            .parse::<hdf5::types::VarLenUnicode>()?,
    )?;

    let layout = ArticleLayout::new(179.32, 10.)?;
    let mut f = layout.figure(1., 64.)?;
    let colors = ["#1f4e79", "#b5532a"];
    let sites: Vec<String> = {
        let mut v: Vec<String> = Vec::new();
        for r in &rows {
            if !v.contains(&r.site) {
                v.push(r.site.clone());
            }
        }
        v
    };
    let xt = vec![0.25, 0.5, 1., 2., 4.];
    let xl: Vec<String> = ["0.25", "0.5", "1", "2", "4"].iter().map(|s| s.to_string()).collect();
    // (a) Point-response widths.
    let mut ax = Axes::new([0.2, 5.], [20., 500.], "Coherent look length (h)", "$-3$\\,dB width (m)");
    ax.xscale = AxisScale::Log10;
    ax.yscale = AxisScale::Log10;
    ax.xticks = xt.clone();
    ax.xticklabels = Some(xl.clone());
    ax.yticks = vec![20., 50., 100., 200., 500.];
    let mut pa = Panel::new(Rect::new(19., 8., 66., 44.), ax);
    let psf: Vec<&Row> = rows.iter().filter(|r| r.cross_m.is_some()).collect();
    if let Some(r2) = psf.iter().min_by(|x, y| (x.look_h - 2.).abs().total_cmp(&(y.look_h - 2.).abs())) {
        let k = r2.cross_m.unwrap() * r2.look_h;
        let mut l = Line::new(vec![[0.2, k / 0.2], [5., k / 5.]], "#8a8a8a");
        l.dash = Some("2 1.5".into());
        l.width_pt = 0.7;
        pa.push(Layer::Line(l));
        pa.label_at("$\\propto 1/T$", [0.36, k / 0.36 * 1.25]).color = "#6a6a6a".into();
    }
    let mut cr: Vec<[f64; 2]> = psf.iter().map(|r| [r.look_h, r.cross_m.unwrap()]).collect();
    cr.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut rr: Vec<[f64; 2]> = psf.iter().map(|r| [r.look_h, r.range_m.unwrap()]).collect();
    rr.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let mut l = Line::new(cr.clone(), colors[0]);
    l.width_pt = 0.9;
    pa.push(Layer::Line(l));
    let mut l = Line::new(rr.clone(), colors[1]);
    l.width_pt = 0.9;
    pa.push(Layer::Line(l));
    for p in &cr {
        marker(&mut pa, p[0], p[1], colors[0], true);
    }
    for p in &rr {
        marker(&mut pa, p[0], p[1], colors[1], false);
    }
    pa.label_at("Doppler direction", [1.25, 330.]).color = colors[0].into();
    pa.label_at("range", [1.6, 52.]).color = colors[1].into();
    pa.label_at("(a)", [0.235, 400.]);
    f.panels.push(pa);
    // (b) Unmodelled height for 1 rad of residual fold phase.
    let mut ax = Axes::new([0.2, 5.], [100., 100000.], "Coherent look length (h)", "Height error for 1 rad (m)");
    ax.xscale = AxisScale::Log10;
    ax.yscale = AxisScale::Log10;
    ax.xticks = xt;
    ax.xticklabels = Some(xl);
    ax.yticks = vec![100., 1000., 10000., 100000.];
    ax.yticklabels = Some(vec!["$10^2$".into(), "$10^3$".into(), "$10^4$".into(), "$10^5$".into()]);
    let mut pb = Panel::new(Rect::new(111., 8., 66., 44.), ax);
    for (k, s) in sites.iter().enumerate() {
        let mut pts: Vec<[f64; 2]> = rows.iter().filter(|r| &r.site == s).map(|r| [r.look_h, r.height_1rad_m]).collect();
        pts.sort_by(|x, y| x[0].total_cmp(&y[0]));
        pts.dedup_by(|x, y| (x[0] - y[0]).abs() < 1e-9);
        let c = colors[k % 2];
        let mut l = Line::new(pts.clone(), c);
        l.width_pt = 0.9;
        pb.push(Layer::Line(l));
        for p in &pts {
            marker(&mut pb, p[0], p[1], c, k == 0);
        }
        // Site names beside their curves (Pythagoras right of its last point, others above the line).
        let at = if s == "Pythagoras" { [2.3, 2600.] } else { [0.5, 25000.] };
        pb.label_at(s.as_str(), at).color = c.into();
    }
    pb.label_at("(b)", [0.235, 60000.]);
    f.panels.push(pb);
    f.save_for_article(&a[1], &format!("figures/memo098/{}", std::path::Path::new(&a[1]).file_name().unwrap().to_string_lossy()))?;
    Ok(())
}
