//! Equal-area mosaic of one field's patch products, with optional circular polarisation ratio.
//!
//! fast-mosaic OUT_H5 OUT_PREFIX LON0 LAT0 HALF_KM PIXEL_KM OC_DIR [SC_DIR] [--db-range LO HI]
//!     [--no-png]
//! fast-mosaic render MOSAIC_H5 OUT_PREFIX [--db-range LO HI]
//! The map is a Lambert azimuthal equal-area grid on the 1737.4 km sphere centred at (LON0, LAT0)
//! (degrees east, north), spanning +-HALF_KM in both axes with square PIXEL_KM pixels; x runs
//! along local east and y along local north at the centre. Every patch-NNNNN.h5 in a directory
//! contributes the mean linear power of its looks (normalized_look_power, receiver-noise units),
//! first multiplied by its focused k-space support density (delay gradient along range times the
//! cross-range Doppler rate at the patch centre), so the map estimates backscatter up to one
//! constant. Each map pixel is mapped to the azimuthal-equidistant offset from each patch centre
//! and samples the patch grid bilinearly; patches are blended in linear power with weight
//! cos^2(pi x / 2h) cos^2(pi y / 2h) over the patch half-width h. With SC_DIR the same is done for
//! the same-sense channel and the circular polarisation ratio SC / OC is formed per pixel from the
//! blended linear powers (both channels in their own receiver-noise units, so it holds up to the
//! ratio of the two system noise temperatures). Writes oc_power, sc_power, cpr, weights and the
//! grid description to OUT_H5, and OUT_PREFIX-oc.png, -sc.png and -cpr.png (grayscale).
//! render --psr PSR_H5 outlines permanent solar shadow (psr-map product on the same mosaic grid).
use anyhow::{ensure, Context, Result};
use lunar_sar::{read_vec, save_vec, text};
use std::path::Path;

const R: f64 = 1737.4;

struct Grid {
    centre: [f64; 3],
    east: [f64; 3],
    north: [f64; 3],
}

fn basis(lon: f64, lat: f64) -> Grid {
    let (lo, la) = (lon.to_radians(), lat.to_radians());
    Grid {
        centre: [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
        east: [-lo.sin(), lo.cos(), 0.],
        north: [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Accumulate one directory of patches into weighted linear power sums on the map grid.
fn accumulate(dir: &Path, g: &Grid, half: f64, px: f64, n: usize) -> Result<(Vec<f64>, Vec<f64>, usize)> {
    let mut sum = vec![0.; n * n];
    let mut wsum = vec![0.; n * n];
    let mut files: Vec<_> = std::fs::read_dir(dir)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.file_name().map_or(false, |f| f.to_string_lossy().starts_with("patch-")) && p.extension().map_or(false, |e| e == "h5"))
        .collect();
    files.sort();
    let mut used = 0;
    for f in &files {
        let h = hdf5::File::open(f).with_context(|| format!("{}", f.display()))?;
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let east = read_vec(&h, "east_km")?;
        let ds = h.dataset("normalized_look_power")?;
        let shape = ds.shape();
        let (nl, m) = (shape[0], shape[1]);
        let raw: Vec<f64> = ds.read_raw()?;
        let gr = read_vec(&h, "range_delay_s_per_km")?;
        let dr = read_vec(&h, "doppler_rate_rad_per_km_s")?;
        let density = gr[0].abs() * dr.iter().map(|v| v.abs()).sum::<f64>() / dr.len() as f64;
        let mut mean = vec![0.; m * m];
        for k in 0..m * m {
            let mut s = 0.;
            let mut cnt = 0;
            for l in 0..nl {
                let v = raw[l * m * m + k];
                if v.is_finite() {
                    s += v;
                    cnt += 1;
                }
            }
            mean[k] = if cnt == nl { s / cnt as f64 * density } else { f64::NAN };
        }
        let p = basis(c[0], c[1]);
        let dx = east[1] - east[0];
        let hw = 0.5 * (east[m - 1] - east[0]) + 0.5 * dx;
        // Pixel bounding box of the patch on the map (angular radius of the patch corner).
        let theta = (hw * 2f64.sqrt() / R).min(1.);
        let pc = [dot(p.centre, g.east), dot(p.centre, g.north), dot(p.centre, g.centre)];
        let cth = pc[2].clamp(-1., 1.);
        let rho_c = 2. * R * ((1. - cth) / 2.).sqrt();
        let s = (pc[0] * pc[0] + pc[1] * pc[1]).sqrt().max(1e-12);
        let (cx, cy) = (rho_c * pc[0] / s, rho_c * pc[1] / s);
        let reach = R * theta * 1.3;
        let ix0 = (((cx - reach + half) / px).floor().max(0.)) as usize;
        let ix1 = ((((cx + reach + half) / px).ceil()).max(0.) as usize).min(n);
        let iy0 = (((cy - reach + half) / px).floor().max(0.)) as usize;
        let iy1 = ((((cy + reach + half) / px).ceil()).max(0.) as usize).min(n);
        if ix0 >= ix1 || iy0 >= iy1 {
            continue;
        }
        used += 1;
        for iy in iy0..iy1 {
            let y = -half + (iy as f64 + 0.5) * px;
            for ix in ix0..ix1 {
                let x = -half + (ix as f64 + 0.5) * px;
                let rho = (x * x + y * y).sqrt();
                if rho >= 2. * R {
                    continue;
                }
                let cc = 2. * (rho / (2. * R)).asin();
                let (ux, uy) = if rho > 1e-12 { (x / rho, y / rho) } else { (0., 0.) };
                let q = [0, 1, 2].map(|k| cc.cos() * g.centre[k] + cc.sin() * (ux * g.east[k] + uy * g.north[k]));
                let ct = dot(q, p.centre).clamp(-1., 1.);
                if ct <= 0. {
                    continue;
                }
                let th = ct.acos();
                let scl = if th > 1e-12 { R * th / th.sin() } else { R };
                let (ex, ny) = (scl * dot(q, p.east), scl * dot(q, p.north));
                if ex.abs() >= hw || ny.abs() >= hw {
                    continue;
                }
                let (fx, fy) = ((ex - east[0]) / dx, (ny - east[0]) / dx);
                if fx < 0. || fy < 0. || fx >= (m - 1) as f64 || fy >= (m - 1) as f64 {
                    continue;
                }
                let (i0, j0) = (fx as usize, fy as usize);
                let (tx, ty) = (fx - i0 as f64, fy - j0 as f64);
                let (mut v, mut wv) = (0., 0.);
                for (dj, wy) in [(0, 1. - ty), (1, ty)] {
                    for (di, wx) in [(0, 1. - tx), (1, tx)] {
                        let s = mean[(j0 + dj) * m + i0 + di];
                        if s.is_finite() {
                            v += wx * wy * s;
                            wv += wx * wy;
                        }
                    }
                }
                if wv < 0.5 {
                    continue;
                }
                let taper = (std::f64::consts::FRAC_PI_2 * ex / hw).cos().powi(2) * (std::f64::consts::FRAC_PI_2 * ny / hw).cos().powi(2);
                sum[iy * n + ix] += taper * v / wv;
                wsum[iy * n + ix] += taper;
            }
        }
    }
    Ok((sum, wsum, used))
}

/// Permanent-shadow overlay: cell-centre coordinates on the rendered map and the solar margin (deg).
type Overlay = (Vec<f64>, Vec<f64>, Vec<f64>);

fn render(out: &str, map: &[f64], n: usize, half: f64, label: &str, db: bool, range: Option<(f64, f64)>, psr: Option<&Overlay>) -> Result<()> {
    use rustplotlib::*;
    let vals: Vec<f64> = map.iter().map(|v| if db { 10. * v.log10() } else { *v }).collect();
    let mut fin: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    ensure!(fin.len() > 100, "nothing to render");
    fin.sort_by(f64::total_cmp);
    let med = if db { fin[fin.len() / 2] } else { 0. };
    let (lo, hi) = range.unwrap_or((fin[fin.len() / 100] - med, fin[fin.len() * 99 / 100] - med));
    let e: Vec<f64> = (0..=n).map(|i| -half + 2. * half * i as f64 / n as f64).collect();
    let data: Vec<f64> = vals.iter().map(|v| if v.is_finite() { (v - med).clamp(lo, hi) } else { lo }).collect();
    let w = 150.;
    let mut fig = Figure::new(IntendedUse::Custom { width_mm: 170., font_pt: 9. });
    fig.width_mm = 170.;
    fig.height_mm = w + 30.;
    fig.raster_dpi = 300.;
    let sc = fig.scale(Scale::new([lo, hi], Normalization::Linear, lunar_sar::power_colormap())?);
    let ax = Axes::new([e[0], e[n]], [e[0], e[n]], "East (km)", "North (km)");
    let mut panel = Panel::new(Rect::new(14., 4., w, w), ax);
    panel.push(Layer::Pcolormesh(Field::new(e.clone(), e, data, sc)?));
    if let Some((x, y, m)) = psr {
        // Outline of permanent solar shadow (upper solar limb never above the terrain horizon).
        let ps = fig.scale(Scale::new([-1., 1.], Normalization::Linear, ColorMap::plasma())?);
        let mut c = Contour::new(x.clone(), y.clone(), m.clone(), vec![0., 1000.], ps, false)?;
        c.width_pt = 0.6;
        panel.push(Layer::Contour(c));
    }
    fig.panels.push(panel);
    let span = hi - lo;
    let st = [0.05, 0.1, 0.2, 0.25, 0.5, 1., 2., 4., 5., 10.].into_iter().find(|s| span / s <= 6.).unwrap_or(20.);
    let ticks: Vec<f64> = ((lo / st).ceil() as i32..=(hi / st).floor() as i32).map(|i| i as f64 * st).collect();
    let mut bar = Colorbar::new(Rect::new(14., w + 14., w, 2.), sc, label.to_string(), ticks);
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(out)?;
    Ok(())
}

/// Block-average a square map (linear values, NaN = empty) by an integer factor.
fn decimate(m: &[f64], n: usize, k: usize) -> (Vec<f64>, usize) {
    let nn = n / k;
    let mut o = vec![f64::NAN; nn * nn];
    for j in 0..nn {
        for i in 0..nn {
            let (mut s, mut c) = (0., 0);
            for dj in 0..k {
                for di in 0..k {
                    let v = m[(j * k + dj) * n + i * k + di];
                    if v.is_finite() {
                        s += v;
                        c += 1;
                    }
                }
            }
            if 2 * c >= k * k {
                o[j * nn + i] = s / c as f64;
            }
        }
    }
    (o, nn)
}

/// Render OC, SC and CPR from a mosaic product, block-averaged to at most 2000 pixels across.
fn render_all(h5: &str, prefix: &str, db_range: Option<(f64, f64)>, psr: Option<&str>) -> Result<()> {
    let f = hdf5::File::open(h5)?;
    let half = read_vec(&f, "half_width_km")?[0];
    // A permanent-shadow product on the parent mosaic grid, shifted to this map's centre.
    let overlay: Option<Overlay> = match psr {
        None => None,
        Some(path) => {
            let g = hdf5::File::open(path)?;
            let (gh, gp) = (read_vec(&g, "half_width_km")?[0], read_vec(&g, "pixel_km")?[0]);
            let c0 = read_vec(&g, "first_column_row")?;
            let shape = g.dataset("sun_margin_deg")?.shape();
            let m: Vec<f64> = g.dataset("sun_margin_deg")?.read_raw()?;
            let centre = read_vec(&f, "crop_centre_km").unwrap_or(vec![0., 0.]);
            let x: Vec<f64> = (0..shape[1]).map(|i| -gh + (c0[0] + i as f64 + 0.5) * gp - centre[0]).collect();
            let y: Vec<f64> = (0..shape[0]).map(|j| -gh + (c0[1] + j as f64 + 0.5) * gp - centre[1]).collect();
            Some((x, y, m))
        }
    };
    let get = |name: &str| -> Result<Option<(Vec<f64>, usize)>> {
        let Ok(d) = f.dataset(name) else { return Ok(None) };
        let n = d.shape()[0];
        let v: Vec<f32> = d.read_raw()?;
        let v: Vec<f64> = v.into_iter().map(|x| x as f64).collect();
        let k = n.div_ceil(2000).max(1);
        Ok(Some(if k > 1 { decimate(&v, n, k) } else { (v, n) }))
    };
    if let Some((oc, n)) = get("oc_power")? {
        render(&format!("{prefix}-oc.png"), &oc, n, half, "OC backscatter relative to the map median (dB)", true, db_range, overlay.as_ref())?;
    }
    if let Some((sc, n)) = get("sc_power")? {
        render(&format!("{prefix}-sc.png"), &sc, n, half, "SC backscatter relative to the map median (dB)", true, db_range, overlay.as_ref())?;
    }
    if let (Some((oc, n)), Some((sc, _))) = (get("oc_power")?, get("sc_power")?) {
        let cpr: Vec<f64> = sc.iter().zip(&oc).map(|(s, o)| if s.is_finite() && o.is_finite() && *o > 0. { s / o } else { f64::NAN }).collect();
        let mut c: Vec<f64> = cpr.iter().copied().filter(|v| v.is_finite()).collect();
        c.sort_by(f64::total_cmp);
        let hi = c[c.len() * 99 / 100].min(2.);
        render(&format!("{prefix}-cpr.png"), &cpr, n, half, "Circular polarisation ratio SC/OC", false, Some((0., hi)), overlay.as_ref())?;
    }
    Ok(())
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let no_png = a.iter().position(|v| v == "--no-png").map(|i| a.remove(i)).is_some();
    let db_range = a.iter().position(|v| v == "--db-range").map(|i| {
        let v: Vec<f64> = a.drain(i..i + 3).skip(1).map(|s| s.parse().unwrap()).collect();
        (v[0], v[1])
    });
    let psr = a.iter().position(|v| v == "--psr").map(|i| a.drain(i..i + 2).nth(1).unwrap());
    if a.get(1).map(String::as_str) == Some("render") {
        ensure!(a.len() >= 4, "usage: fast-mosaic render MOSAIC_H5 OUT_PREFIX [--db-range LO HI] [--psr PSR_H5]");
        return render_all(&a[2], &a[3], db_range, psr.as_deref());
    }
    ensure!(a.len() >= 8, "usage: fast-mosaic OUT_H5 OUT_PREFIX LON0 LAT0 HALF_KM PIXEL_KM OC_DIR [SC_DIR] [--db-range LO HI]");
    let (lon0, lat0, half, px): (f64, f64, f64, f64) = (a[3].parse()?, a[4].parse()?, a[5].parse()?, a[6].parse()?);
    let n = (2. * half / px).round() as usize;
    let g = basis(lon0, lat0);
    let (os, ow, nu) = accumulate(Path::new(&a[7]), &g, half, px, n)?;
    println!("OC: {nu} patches on the map");
    let oc: Vec<f64> = os.iter().zip(&ow).map(|(s, w)| if *w > 1e-6 { s / w } else { f64::NAN }).collect();
    let f = hdf5::File::create(&a[1])?;
    let to32 = |v: &[f64]| v.iter().map(|x| *x as f32).collect::<Vec<f32>>();
    f.new_dataset::<f32>().shape((n, n)).create("oc_power")?.write_raw(&to32(&oc))?;
    f.new_dataset::<f32>().shape((n, n)).create("oc_weight")?.write_raw(&to32(&ow))?;
    save_vec(&f, "centre_lon_lat_deg", &[lon0, lat0])?;
    save_vec(&f, "half_width_km", &[half])?;
    save_vec(&f, "pixel_km", &[px])?;
    text(&f, "layout", "Lambert azimuthal equal-area on the 1737.4 km sphere centred at centre_lon_lat_deg; row j, column i at x = -half + (i + 0.5) pixel, y = -half + (j + 0.5) pixel (x local east, y local north at the centre). Powers are support-density-weighted look means in receiver-noise units.")?;
    if a.len() > 8 {
        let (ss, sw, ns) = accumulate(Path::new(&a[8]), &g, half, px, n)?;
        println!("SC: {ns} patches on the map");
        let sc: Vec<f64> = ss.iter().zip(&sw).map(|(s, w)| if *w > 1e-6 { s / w } else { f64::NAN }).collect();
        let cpr: Vec<f64> = sc.iter().zip(&oc).map(|(s, o)| if s.is_finite() && o.is_finite() && *o > 0. { s / o } else { f64::NAN }).collect();
        f.new_dataset::<f32>().shape((n, n)).create("sc_power")?.write_raw(&to32(&sc))?;
        f.new_dataset::<f32>().shape((n, n)).create("sc_weight")?.write_raw(&to32(&sw))?;
        f.new_dataset::<f32>().shape((n, n)).create("cpr")?.write_raw(&to32(&cpr))?;
        text(&f, "cpr_note", "cpr = sc_power / oc_power per pixel; each channel is in its own receiver-noise units, so the ratio holds up to the ratio of the two system noise temperatures.")?;
    }
    drop(f);
    if !no_png {
        render_all(&a[1], &a[2], db_range, psr.as_deref())?;
    }
    Ok(())
}
