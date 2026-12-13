//! Side-by-side FAST radar map and LROC WAC on the same Lambert equal-area grid.
//!
//! plot-fast-lroc CROP_H5 OUT_PNG [--pol oc|sc]
//! [--local-km K] [--db-range LO HI]
//! CROP_H5 is crop_lroc.py output: radar power and LROC WAC DN cropped to the same LAEA square. Left: radar power in dB
//! relative to the median, or with --local-km to the mean over a K km box (local contrast),
//! 1-99 percent gray scale; right: WAC DN, 1-99 percent gray scale.
use anyhow::{ensure, Result};
use rustplotlib::*;

fn read2(h: &hdf5::File, k: &str) -> Result<(Vec<f64>, usize, usize)> {
    let d = h.dataset(k)?;
    let shape = d.shape(); ensure!(shape.len()==2 && shape[0]>0 && shape[1]>0);
    Ok((d.read_raw::<f32>()?.into_iter().map(f64::from).collect(), shape[1], shape[0]))
}
fn scalar(h: &hdf5::File, k: &str) -> Result<Vec<f64>> {
    Ok(h.dataset(k)?.read_raw::<f64>()?)
}
fn pct(v: &[f64]) -> (f64, f64) {
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    s.sort_by(f64::total_cmp);
    (s[s.len() / 100], s[s.len() * 99 / 100])
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let db_range = a.iter().position(|v| v == "--db-range").map(|i| { let v: Vec<f64> = a.drain(i..i + 3).skip(1).map(|x| x.parse().unwrap()).collect(); (v[0], v[1]) });
    let local_km = a.iter().position(|v| v == "--local-km").map(|i| a.drain(i..i + 2).nth(1).unwrap().parse::<f64>().unwrap());
    let pol = a.iter().position(|v| v == "--pol").map(|i| a.drain(i..i + 2).nth(1).unwrap()).unwrap_or("oc".into());
    ensure!(a.len() >= 3, "usage: plot-fast-lroc CROP_H5 OUT_PNG [--pol oc|sc]");
    // Crop file from crop_lroc.py: oc_power/sc_power and wac_dn on one grid with x0_km, y0_km, pixel_km.
    let h = hdf5::File::open(&a[1])?;
    let (p, m, n) = read2(&h, &format!("{pol}_power"))?;
    let (q, wm, wn) = read2(&h, "wac_dn")?; ensure!((m,n)==(wm,wn));
    let (x0, y0, px) = (scalar(&h, "x0_km")?[0], scalar(&h, "y0_km")?[0], scalar(&h, "pixel_km")?[0]);
    let e: Vec<f64> = (0..=m).map(|k| x0 + k as f64 * px).collect();
    let f: Vec<f64> = (0..=n).map(|k| y0 + k as f64 * px).collect();
    let rd: Vec<f64> = p.iter().map(|z| if *z > 0. { 10. * z.log10() } else { f64::NAN }).collect();
    let wd = q;
    // Local contrast: each pixel's dB minus the mean dB over a (2r+1)^2 box of finite pixels. This removes
    // the large-scale beam, gain-correction and scattering-law trends so terrain is visible across the disc.
    let rd: Vec<f64> = if let Some(lk) = local_km {
    let r = (lk / 2. / px).round() as usize;
    let mut cs = vec![0f64; (m + 1) * (n + 1)];
    let mut cn = vec![0f64; (m + 1) * (n + 1)];
    for j in 0..n { for i in 0..m {
        let v = rd[j * m + i];
        let (a, b) = if v.is_finite() { (v, 1.) } else { (0., 0.) };
        cs[(j + 1) * (m + 1) + i + 1] = a + cs[j * (m + 1) + i + 1] + cs[(j + 1) * (m + 1) + i] - cs[j * (m + 1) + i];
        cn[(j + 1) * (m + 1) + i + 1] = b + cn[j * (m + 1) + i + 1] + cn[(j + 1) * (m + 1) + i] - cn[j * (m + 1) + i];
    } }
    (0..m * n).map(|k| {
        let (j, i) = (k / m, k % m);
        let (j0, j1, i0, i1) = (j.saturating_sub(r), (j + r + 1).min(n), i.saturating_sub(r), (i + r + 1).min(m));
        let g = |c: &[f64]| c[j1 * (m + 1) + i1] - c[j0 * (m + 1) + i1] - c[j1 * (m + 1) + i0] + c[j0 * (m + 1) + i0];
        let n = g(&cn);
        if rd[k].is_finite() && n > 0. { rd[k] - g(&cs) / n } else { f64::NAN }
    }).collect::<Vec<f64>>()
    } else {
        let mut fin: Vec<f64> = rd.iter().copied().filter(|v| v.is_finite()).collect();
        fin.sort_by(f64::total_cmp);
        let med = fin[fin.len() / 2];
        rd.iter().map(|v| v - med).collect()
    };
    let (rl, rh) = db_range.unwrap_or_else(|| pct(&rd));
    let (wl, wh) = pct(&wd);
    let pw = 120.; let ph = (pw * n as f64 / m as f64).max(36.);
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 2. * pw + 46., font_pt: 9. });
    fig.width_mm = 2. * pw + 46.;
    fig.height_mm = ph + 30.;
    fig.raster_dpi = 300.;
    let sr = fig.scale(Scale::new([rl, rh], Normalization::Linear, lunar_sar::power_colormap())?);
    let sw = fig.scale(Scale::new([wl, wh], Normalization::Linear, lunar_sar::power_colormap())?);
    let clampv = |v: &[f64], lo: f64, hi: f64| v.iter().map(|z| if z.is_finite() { z.clamp(lo, hi) } else { lo }).collect::<Vec<f64>>();
    let mut left = Panel::new(Rect::new(22., 4., pw, ph), Axes::new([e[0], e[m]], [f[0], f[n]], "East (km)", "North (km)"));
    left.push(Layer::Pcolormesh(Field::new(e.clone(), f.clone(), clampv(&rd, rl, rh), sr)?));
    let mut right = Panel::new(Rect::new(22. + pw + 18., 4., pw, ph), Axes::new([e[0], e[m]], [f[0], f[n]], "East (km)", ""));
    right.push(Layer::Pcolormesh(Field::new(e.clone(), f.clone(), clampv(&wd, wl, wh), sw)?));
    fig.panels.push(left);
    fig.panels.push(right);
    let span = rh - rl;
    let st = [1., 2., 4., 5., 10.].into_iter().find(|s| span / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = ((rl / st).ceil() as i32..=(rh / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(22., ph + 14., pw, 2.), sr, match local_km { Some(k) => format!("{} backscatter relative to its {k:.0} km neighbourhood (dB)", pol.to_uppercase()), None => format!("{} backscatter relative to the median (dB)", pol.to_uppercase()) }, ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    let mut bw = Colorbar::new(Rect::new(22. + pw + 18., ph + 14., pw, 2.), sw, "LROC WAC (DN)".to_string(), vec![]);
    bw.horizontal = true;
    fig.colorbars.push(bw);
    fig.save(&a[2])?;
    Ok(())
}
