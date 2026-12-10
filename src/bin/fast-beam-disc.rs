//! FAST receive-beam footprints on the lunar disc for the SYISR-FAST lunar observations.
//!
//! fast-beam-disc KERNEL_DIR OUT.h5 OUT.png PASS... [--lib CSPICE]
//! PASS = POINTING_TXT:SUBSECTIONS_TXT:TITLE
//!
//! The commanded FAST track (MJD UTC, azimuth from north through east, elevation; degrees) gives
//! the boresight for each field at its dwell mid-time, as a direction from the centre of the
//! reflector sphere (WGS84 25d39'10.626537" N, 106d51'24.000740" E, 1110.029 m; the fixed phase
//! reference of the moving paraboloid). The beam is the far-field power pattern of a 300 m
//! illuminated aperture at 430 MHz with a parabolic-on-pedestal illumination of -11 dB edge taper
//! (assumed; no measured 430 MHz beam). Each panel shows the disc as seen from FAST at the pass
//! mid-time (celestial north up, celestial west right; arcmin from the Moon centre), a 30-degree
//! Moon_ME graticule for orientation only, and the -3 dB and -10 dB contours of every field. A
//! surface point's gain uses its own direction from FAST at the field's mid-time, so lunar motion
//! during the pass is included.
use anyhow::{ensure, Context, Result};
use lunar_sar::{save_vec, spice::*, LIGHT};
use rustplotlib::*;
use std::path::Path;

const R_MOON: f64 = 1737.4;
const FC: f64 = 430e6;
const D_ILL: f64 = 300.;
const EDGE_TAPER_DB: f64 = -11.;

fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
/// Bessel J_n(x) by the integral representation (adequate for |x| < 40).
fn bessel(n: i32, x: f64) -> f64 {
    let m = 400;
    (0..m).map(|i| {
        let t = std::f64::consts::PI * (i as f64 + 0.5) / m as f64;
        (n as f64 * t - x * t.sin()).cos()
    }).sum::<f64>() / m as f64
}
/// Normalized power pattern of the tapered circular aperture at off-axis angle theta (rad).
fn beam(theta: f64) -> f64 {
    let lam = LIGHT * 1e3 / FC;
    let c = 10f64.powf(EDGE_TAPER_DB / 20.);
    let u = std::f64::consts::PI * D_ILL * theta.sin() / lam;
    let e0 = c / 2. + (1. - c) / 4.;
    let e = if u < 1e-6 { e0 } else { c * bessel(1, u) / u + (1. - c) * 2. * bessel(2, u) / (u * u) };
    (e / e0).powi(2)
}

struct Geo<'a> {
    s: &'a Spice,
    fast: V,
}
impl Geo<'_> {
    fn fast(&self, et: f64) -> Result<V> {
        Ok(add(self.s.position("EARTH", et)?, self.s.rotate("ITRF93", "J2000", et, self.fast)?))
    }
    /// Moon centre at the light-time-corrected bounce epoch for an observer at `obs`, time et.
    fn moon(&self, et: f64, obs: V) -> Result<(V, f64)> {
        let mut tb = et - 1.28;
        let mut m = self.s.position("MOON", tb)?;
        for _ in 0..3 {
            tb = et - norm(sub(m, obs)) / LIGHT;
            m = self.s.position("MOON", tb)?;
        }
        Ok((m, tb))
    }
    /// J2000 boresight from azimuth/elevation (degrees) at the FAST sphere centre.
    fn boresight(&self, et: f64, az: f64, el: f64) -> Result<V> {
        let (la, lo) = (25.652951816f64.to_radians(), 106.856666872f64.to_radians());
        let e = [-lo.sin(), lo.cos(), 0.];
        let n = [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()];
        let u = [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()];
        let (az, el) = (az.to_radians(), el.to_radians());
        let d = add(add(mul(e, az.sin() * el.cos()), mul(n, az.cos() * el.cos())), mul(u, el.sin()));
        self.s.rotate("ITRF93", "J2000", et, d)
    }
}

/// Sky frame at a reference epoch: Moon direction, celestial-west and north unit vectors.
struct Sky {
    obs: V,
    moon: V,
    tb: f64,
    m: V,
    w: V,
    n: V,
}
impl Sky {
    fn new(g: &Geo, et: f64) -> Result<Self> {
        let obs = g.fast(et)?;
        let (moon, tb) = g.moon(et, obs)?;
        let m = unit(sub(moon, obs));
        let east = unit(cross([0., 0., 1.], m));
        let n = cross(m, east);
        Ok(Self { obs, moon, tb, m, w: mul(east, -1.), n })
    }
    fn arcmin(&self, d: V) -> [f64; 2] {
        let d = unit(d);
        let k = 180. * 60. / std::f64::consts::PI;
        [dot(d, self.w) / dot(d, self.m) * k, dot(d, self.n) / dot(d, self.m) * k]
    }
    /// Moon_ME surface vector (km) seen in sky offset xy (arcmin), if on the disc.
    fn surface(&self, g: &Geo, xy: [f64; 2]) -> Result<Option<V>> {
        let k = std::f64::consts::PI / (180. * 60.);
        let d = unit(add(add(self.m, mul(self.w, xy[0] * k)), mul(self.n, xy[1] * k)));
        let oc = sub(self.obs, self.moon);
        let b = dot(d, oc);
        let disc = b * b - (dot(oc, oc) - R_MOON * R_MOON);
        if disc < 0. {
            return Ok(None);
        }
        let s = -b - disc.sqrt();
        let p = sub(add(self.obs, mul(d, s)), self.moon);
        Ok(Some(g.s.rotate("J2000", "MOON_ME", self.tb, p)?))
    }
    /// Sky offset of a Moon_ME surface vector, if it faces the observer.
    fn project(&self, g: &Geo, p_me: V) -> Result<Option<[f64; 2]>> {
        let p = g.s.rotate("MOON_ME", "J2000", self.tb, p_me)?;
        let x = add(self.moon, p);
        if dot(p, sub(self.obs, x)) <= 0. {
            return Ok(None);
        }
        Ok(Some(self.arcmin(sub(x, self.obs))))
    }
}

/// Field dwell: name, Moon_ME lon/lat of the field centre, start and end (UTC seconds).
struct Field {
    name: String,
    lon: f64,
    lat: f64,
    t0: f64,
    t1: f64,
}
fn local_to_utc(s: &str) -> Result<f64> {
    let t = chrono::NaiveDateTime::parse_from_str(s.trim(), "%Y %b %d %H:%M:%S%.3f").with_context(|| format!("time {s}"))?;
    Ok(t.and_utc().timestamp() as f64 - 8. * 3600. + t.and_utc().timestamp_subsec_millis() as f64 * 1e-3)
}
fn read_fields(path: &str) -> Result<Vec<Field>> {
    let txt = std::fs::read_to_string(path)?;
    let mut out: Vec<Field> = Vec::new();
    for l in txt.lines() {
        let l = l.trim();
        if let Some(rest) = l.strip_prefix("Moon Section ") {
            let (name, rest) = rest.split_once(':').unwrap();
            let rest = rest.trim();
            if let Some(times) = rest.strip_prefix("from ") {
                let (a, b) = times.split_once(" to ").unwrap();
                let a = a.replace("OCT", "Oct");
                let b = b.replace("OCT", "Oct");
                let f = out.iter_mut().rev().find(|f| f.name == name).unwrap();
                f.t0 = local_to_utc(&a)?;
                f.t1 = local_to_utc(&b)?;
            } else {
                let v: Vec<f64> = rest.split(|c: char| c == ',' || c.is_whitespace()).filter_map(|x| x.parse().ok()).collect();
                out.push(Field { name: name.trim().to_string(), lon: v[0], lat: v[1], t0: 0., t1: 0. });
            }
        }
    }
    ensure!(!out.is_empty(), "no fields in {path}");
    Ok(out)
}
fn read_track(path: &str) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (mut t, mut az, mut el) = (vec![], vec![], vec![]);
    for l in std::fs::read_to_string(path)?.lines() {
        let v: Vec<f64> = l.split_whitespace().filter_map(|x| x.parse().ok()).collect();
        if v.len() >= 3 {
            t.push((v[0] - 40587.) * 86400.);
            az.push(v[1]);
            el.push(v[2]);
        }
    }
    Ok((t, az, el))
}
fn interp(x: &[f64], y: &[f64], t: f64) -> f64 {
    let i = x.partition_point(|&v| v < t).clamp(1, x.len() - 1);
    y[i - 1] + (y[i] - y[i - 1]) * (t - x[i - 1]) / (x[i] - x[i - 1])
}
fn ll(p: V) -> (f64, f64) {
    (p[1].atan2(p[0]).to_degrees().rem_euclid(360.), (p[2] / norm(p)).asin().to_degrees())
}
fn me(lon: f64, lat: f64) -> V {
    let (lo, la) = (lon.to_radians(), lat.to_radians());
    [R_MOON * la.cos() * lo.cos(), R_MOON * la.cos() * lo.sin(), R_MOON * la.sin()]
}

fn main() -> Result<()> {
    let mut a: Vec<String> = std::env::args().collect();
    let lib = a.iter().position(|v| v == "--lib").map(|i| a.drain(i..i + 2).nth(1).unwrap()).unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib".into());
    ensure!(a.len() >= 5, "usage: fast-beam-disc KERNEL_DIR OUT.h5 OUT.png POINTING:SUBSECTIONS:TITLE...");
    let s = Spice::new(&lib, Path::new(&a[1]), "de442s.bsp")?;
    let g = Geo { s: &s, fast: geodetic(25.652951816, 106.856666872, 1.110029) };
    let h5 = hdf5::File::create(&a[2])?;
    // Beam pattern.
    let th: Vec<f64> = (0..=600).map(|i| i as f64 * 0.05).collect(); // arcmin
    let pat: Vec<f64> = th.iter().map(|t| 10. * beam((t / 60.).to_radians()).log10()).collect();
    let hp = th.iter().zip(&pat).find(|(_, p)| **p < -3.0103).map(|(t, _)| 2. * t).unwrap();
    eprintln!("Assumed beam: HPBW {hp:.2} arcmin (300 m, 430 MHz, {EDGE_TAPER_DB} dB edge taper)");
    save_vec(&h5, "beam_offset_arcmin", &th)?;
    save_vec(&h5, "beam_power_db", &pat)?;
    let passes: Vec<(String, String, String)> = a[4..].iter().map(|p| {
        let v: Vec<&str> = p.splitn(3, ':').collect();
        (v[0].to_string(), v[1].to_string(), v[2].to_string())
    }).collect();
    let n_p = passes.len();
    // A .pdf output is a memo figure: article width, no titles, panel letters instead.
    let article = a[3].ends_with(".pdf");
    let (pw, gap, x0, y0) = if article { (34., 36., 16., 4.) } else { (68., 80., 18., 12.) };
    let mut fig = if article {
        ArticleLayout::new(179.32, 10.)?.figure(1., 50.)?
    } else {
        let mut f = Figure::new(IntendedUse::ArticleWide);
        f.width_mm = 80. * (n_p as f64 + 1.) + 20.;
        f.height_mm = 100.;
        f.raster_dpi = 200.;
        f
    };
    let letters = ["(a)", "(b)", "(c)", "(d)", "(e)"];
    for (pi, (track, subs, title)) in passes.iter().enumerate() {
        let fields = read_fields(subs)?;
        let (tt, az, el) = read_track(track)?;
        let tref = 0.5 * (fields[0].t0 + fields.last().unwrap().t1);
        let sky = Sky::new(&g, s.et(tref)?)?;
        let rad = (R_MOON / norm(sub(sky.moon, sky.obs))).asin().to_degrees() * 60.;
        let lim = (rad * 1.12).ceil();
        let mut ax = Axes::new([-lim, lim], [-lim, lim], if article { "West (arcmin)" } else { "Celestial west of Moon centre (arcmin)" }, if pi == 0 { if article { "North (arcmin)" } else { "Celestial north of Moon centre (arcmin)" } } else { "" });
        ax.xticks = if article { vec![-10., 0., 10.] } else { vec![-15., -10., -5., 0., 5., 10., 15.] };
        ax.yticks = ax.xticks.clone();
        if article && pi > 0 {
            ax.show_y_axis = false;
        }
        let mut panel = Panel::new(Rect::new(x0 + pi as f64 * gap, y0, pw, pw), ax);
        // Disc outline and graticule (orientation only).
        let limb: Vec<[f64; 2]> = (0..=360).map(|i| {
            let t = (i as f64).to_radians();
            [rad * t.cos(), rad * t.sin()]
        }).collect();
        let mut l = Line::new(limb, "#000000");
        l.width_pt = 0.8;
        panel.push(Layer::Line(l));
        for k in 0..12 {
            let lon = k as f64 * 30.;
            let pts: Vec<Option<[f64; 2]>> = (-90..=90).map(|la| sky.project(&g, me(lon, la as f64)).ok().flatten()).collect();
            for seg in pts.split(|p| p.is_none()) {
                if seg.len() > 1 {
                    let mut l = Line::new(seg.iter().map(|p| p.unwrap()).collect(), "#c8c8c8");
                    l.width_pt = 0.4;
                    l.protect_from_legend = false;
                    panel.push(Layer::Line(l));
                }
            }
        }
        for la in [-60, -30, 0, 30, 60] {
            let pts: Vec<Option<[f64; 2]>> = (0..=360).map(|lo| sky.project(&g, me(lo as f64, la as f64)).ok().flatten()).collect();
            for seg in pts.split(|p| p.is_none()) {
                if seg.len() > 1 {
                    let mut l = Line::new(seg.iter().map(|p| p.unwrap()).collect(), "#c8c8c8");
                    l.width_pt = 0.4;
                    l.protect_from_legend = false;
                    panel.push(Layer::Line(l));
                }
            }
        }
        let grp = h5.create_group(&format!("pass{pi}"))?;
        let (mut bl, mut bb, mut tl, mut tbb) = (vec![], vec![], vec![], vec![]);
        for f in &fields {
            let tm = 0.5 * (f.t0 + f.t1);
            let et = s.et(tm)?;
            let obs = g.fast(et)?;
            let (moon, tb) = g.moon(et, obs)?;
            let b = g.boresight(et, interp(&tt, &az, tm), interp(&tt, &el, tm))?;
            // Boresight intersection with the sphere (for the table check).
            let oc = sub(obs, moon);
            let q = dot(b, oc);
            let disc = q * q - (dot(oc, oc) - R_MOON * R_MOON);
            ensure!(disc > 0., "field {} boresight misses the Moon", f.name);
            let p = s.rotate("J2000", "MOON_ME", tb, sub(add(obs, mul(b, -q - disc.sqrt())), moon))?;
            let (lo, la) = ll(p);
            let ang = |lo1: f64, la1: f64| {
                let (x, y) = (me(lo1, la1), me(lo, la));
                (dot(x, y) / (R_MOON * R_MOON)).clamp(-1., 1.).acos().to_degrees()
            };
            eprintln!("{title} field {}: tabulated {:.2} E {:.2} N; commanded boresight hits {:.2} E {:.2} N ({:.2} deg apart)", f.name, f.lon, f.lat, lo, la, ang(f.lon, f.lat));
            bl.push(lo);
            bb.push(la);
            tl.push(f.lon);
            tbb.push(f.lat);
            // Gain of a disc point for this field: its own direction from FAST at the field mid-time.
            let gain = |xy: [f64; 2]| -> Result<Option<f64>> {
                let Some(pme) = sky.surface(&g, xy)? else { return Ok(None) };
                let x = add(moon, s.rotate("MOON_ME", "J2000", tb, pme)?);
                let d = unit(sub(x, obs));
                Ok(Some(10. * beam(dot(d, b).clamp(-1., 1.).acos()).log10()))
            };
            let c0 = sky.project(&g, p)?.unwrap_or([0., 0.]);
            for (lev, col, dash) in [(-3.0103, "#000000", None), (-10., "#000000", Some("3,2".to_string()))] {
                let mut ring = Vec::new();
                for k in 0..=180 {
                    let phi = (k as f64 * 2.).to_radians();
                    let (mut r0, mut r1) = (0., 2. * rad);
                    let mut edge = None;
                    for _ in 0..40 {
                        let r = 0.5 * (r0 + r1);
                        match gain([c0[0] + r * phi.cos(), c0[1] + r * phi.sin()])? {
                            Some(v) if v > lev => r0 = r,
                            Some(_) => r1 = r,
                            None => {
                                r1 = r;
                                edge = Some(r);
                            }
                        }
                    }
                    let _ = edge;
                    ring.push([c0[0] + r0 * phi.cos(), c0[1] + r0 * phi.sin()]);
                }
                let mut l = Line::new(ring, col);
                l.width_pt = if dash.is_none() { 1.0 } else { 0.7 };
                l.dash = dash;
                panel.push(Layer::Line(l));
            }
            panel.label_at(format!("\\textbf{{{}}}", f.name), c0);
        }
        grp.new_dataset_builder().with_data(&bl).create("boresight_lon_deg")?;
        grp.new_dataset_builder().with_data(&bb).create("boresight_lat_deg")?;
        grp.new_dataset_builder().with_data(&tl).create("tabulated_lon_deg")?;
        grp.new_dataset_builder().with_data(&tbb).create("tabulated_lat_deg")?;
        if article {
            panel.label_at(letters[pi], [-lim * 0.92, lim * 0.9]);
        } else {
            fig.labels.push(Label::new(title.clone(), 52. + pi as f64 * 80., 6.));
        }
        fig.panels.push(panel);
    }
    // Beam pattern panel.
    let mut ax = Axes::new([0., 30.], [-40., 0.], "Off-axis angle (arcmin)", if article { "Gain (dB)" } else { "Assumed power pattern (dB)" });
    ax.xticks = if article { vec![0., 10., 20., 30.] } else { vec![0., 5., 10., 15., 20., 25., 30.] };
    ax.yticks = vec![-40., -30., -20., -10., 0.];
    let mut panel = Panel::new(if article { Rect::new(x0 + n_p as f64 * gap + 19., y0, pw - 3., pw) } else { Rect::new(18. + n_p as f64 * 80. + 6., 12., 62., 68.) }, ax);
    let mut l = Line::new(th.iter().zip(&pat).map(|(t, p)| [*t, p.max(-40.)]).collect(), "#000000");
    l.width_pt = 1.1;
    panel.push(Layer::Line(l));
    if article {
        panel.label_at(letters[n_p], [26.5, -2.5]);
        fig.panels.push(panel);
        let name = Path::new(&a[3]).file_name().unwrap().to_string_lossy().to_string();
        fig.save_for_article(&a[3], &format!("figures/memo116/{name}"))?;
    } else {
        fig.panels.push(panel);
        fig.labels.push(Label::new(format!("300 m aperture, 430 MHz, {EDGE_TAPER_DB:.0} dB edge taper; HPBW {hp:.1}$'$"), 55. + n_p as f64 * 80., 6.));
        fig.save(&a[3])?;
    }
    Ok(())
}
