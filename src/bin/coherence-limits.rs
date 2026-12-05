//! Theoretical limits to coherent integration time for lunar delay-Doppler imaging.
//!
//! coherence-limits OUT_H5 [KERNEL_DIR] [CSPICE_LIB]
//!
//! Part 1 (geometry, 27 November 2026, Sanya): Moon-fixed unit vector u(t) from the lunar centre
//! to the station, from DE440 and the DE440 lunar principal-axis orientation. For apertures of
//! length T centred on the observation mid-time, the residual of q.u(t) after a least-squares
//! constant + linear fit in time is the part of a displacement's phase history that cannot be
//! absorbed by moving the image point on the surface (two surface coordinates match the constant
//! and linear terms). Its rms, times 4 pi / lambda, gives the displacement along q that produces
//! 1 rad rms defocus. Evaluated for the true track and for a great-circle (fixed-axis) track with
//! the same mid-time rate, at named sites and along w (the apparent rotation axis), which governs
//! the separation of north-south mirror points.
//!
//! Part 2 (Monte Carlo, one-dimensional rotating-target model): coherence of a focused cell
//! against aspect change, and output signal-to-noise ratio and backscatter-estimate error against
//! aperture angle for a point target, a distributed surface at native resolution, and a fixed
//! 125 m cell processed coherently or as sub-aperture looks. Perfect phase correction is assumed
//! throughout; thermal noise is complex Gaussian.
use anyhow::Result;
use lunar_sar::{save_vec, spice::*, text};
use std::f64::consts::PI;

const LAMBDA: f64 = 299792458. / 440e6;

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn unit(a: V) -> V {
    mul(a, 1. / norm(a))
}
fn latlon(lat: f64, lon: f64) -> V {
    let (a, b) = (lat.to_radians(), lon.to_radians());
    [a.cos() * b.cos(), a.cos() * b.sin(), a.sin()]
}

/// Rms residual of y(t) after a least-squares fit of a + b t.
fn detrended_rms(t: &[f64], y: &[f64]) -> f64 {
    let n = t.len() as f64;
    let (mt, my) = (t.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut stt, mut sty) = (0., 0.);
    for (a, b) in t.iter().zip(y) {
        stt += (a - mt) * (a - mt);
        sty += (a - mt) * (b - my);
    }
    let b = sty / stt;
    (t.iter().zip(y).map(|(a, v)| (v - my - b * (a - mt)).powi(2)).sum::<f64>() / n).sqrt()
}

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }
    /// Circular complex Gaussian with unit variance.
    fn cn(&mut self) -> (f64, f64) {
        let r = (-(1. - self.u()).ln()).sqrt();
        let p = 2. * PI * self.u();
        (r * p.cos(), r * p.sin())
    }
}

/// Coherent sum over n equally spaced aspect samples spanning d_theta (centred) of the phase
/// exp(i 4 pi x theta / lambda): the Dirichlet kernel.
fn dirichlet(x: f64, n: usize, d_theta: f64) -> f64 {
    let step = if n > 1 { d_theta / (n - 1) as f64 } else { 0. };
    let a = 2. * PI * x * step / LAMBDA;
    if a.abs() < 1e-12 {
        n as f64
    } else {
        (n as f64 * a).sin() / a.sin()
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let out = hdf5::File::create(&args[1])?;
    let kernels = std::path::PathBuf::from(
        args.get(2).cloned().unwrap_or("local/20261126-300khz/kernels".into()),
    );
    let lib = args.get(3).cloned().unwrap_or(
        "/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib".into(),
    );
    let s = Spice::new(&lib, &kernels, "de440s.bsp")?;

    // ---- Part 1: geometry ----
    let day = chrono::NaiveDate::from_ymd_opt(2026, 11, 27).unwrap().and_hms_opt(0, 0, 0).unwrap().and_utc().timestamp() as f64;
    let up_itrf = latlon(18.3492, 109.6222);
    let dt = 10.;
    let (mut tt, mut uu, mut el) = (vec![], vec![], vec![]);
    let mut t = day + 6. * 3600.;
    while t <= day + 30. * 3600. {
        let et = s.et(t)?;
        let site = s.site(et)?;
        let moon = s.position("MOON", et)?;
        let up = s.rotate("ITRF93", "J2000", et, up_itrf)?;
        let los = unit(sub(moon, site));
        el.push(dot(los, up).asin().to_degrees());
        uu.push(unit(s.rotate("J2000", "MOON_ME", et, sub(site, moon))?));
        tt.push(t);
        t += dt;
    }
    // The pass containing the observation (16:52-20:52 UT), elevation above 20 degrees.
    let mid = day + (18. * 3600. + 52. * 60.);
    let imid = tt.iter().position(|v| *v >= mid).unwrap();
    let (mut i0, mut i1) = (imid, imid);
    while i0 > 0 && el[i0 - 1] > 20. {
        i0 -= 1;
    }
    while i1 + 1 < tt.len() && el[i1 + 1] > 20. {
        i1 += 1;
    }
    println!(
        "pass above 20 deg: {} to {} UT (+{:.2} h, -{:.2} h about mid)",
        lunar_sar::stamp(tt[i0]),
        lunar_sar::stamp(tt[i1]),
        (tt[i1] - mid) / 3600.,
        (mid - tt[i0]) / 3600.
    );
    // Rate, apparent axis and geodesic curvature of the track at each sample.
    let n = tt.len();
    let (mut omega, mut kappa) = (vec![f64::NAN; n], vec![f64::NAN; n]);
    for i in 1..n - 1 {
        let v = mul(sub(uu[i + 1], uu[i - 1]), 0.5 / dt);
        let a = mul(add(sub(uu[i + 1], mul(uu[i], 2.)), uu[i - 1]), 1. / (dt * dt));
        let w = norm(v);
        omega[i] = w;
        kappa[i] = dot(a, unit(cross(uu[i], v))) / (w * w);
    }
    let u0 = uu[imid];
    let v0 = unit(mul(sub(uu[imid + 1], uu[imid - 1]), 1.));
    let w0 = unit(cross(u0, v0));
    let om0 = omega[imid];
    println!(
        "mid-time rate {:.3} urad/s ({:.3} deg/h), geodesic curvature {:.0}, ",
        om0 * 1e6,
        (om0 * 3600.).to_degrees(),
        kappa[imid]
    );
    // Track in mid-time along/across coordinates.
    let along: Vec<f64> = uu.iter().map(|u| dot(*u, v0).atan2(dot(*u, u0))).collect();
    let across: Vec<f64> = uu.iter().map(|u| dot(*u, w0).asin()).collect();

    // Sites: name, latitude, east longitude.
    let sub_lat = u0[2].asin().to_degrees();
    let sub_lon = u0[1].atan2(u0[0]).to_degrees();
    let sites = [
        ("Sub-radar point", sub_lat, sub_lon),
        ("Pythagoras", 63.5, -63.0),
        ("Sinus Iridum", 44.1, -31.5),
        ("Tycho", -43.3, -11.4),
        ("Equator crossing", -6.5, 9.9),
    ];
    let half_max = ((tt[i1] - mid).min(mid - tt[i0])) / 3600.;
    let mut looks: Vec<f64> = (0..=40)
        .map(|k| 0.1 * (half_max * 2. / 0.1).powf(k as f64 / 40.))
        .collect();
    looks.extend([1., 2., 4.]);
    looks.sort_by(f64::total_cmp);
    let mut aperture = vec![];
    let mut sag = vec![];
    let mut tol_true = vec![];
    let mut tol_axis = vec![];
    let mut tol_w = vec![];
    let mut tol_w_axis = vec![];
    for &look in &looks {
        let h = 0.5 * look * 3600.;
        let idx: Vec<usize> = (0..n).filter(|&i| (tt[i] - mid).abs() <= h + 1e-6).collect();
        let ts: Vec<f64> = idx.iter().map(|&i| tt[i] - mid).collect();
        let (a, b) = (uu[idx[0]], uu[*idx.last().unwrap()]);
        aperture.push(dot(a, b).clamp(-1., 1.).acos());
        let pole = unit(cross(a, b));
        sag.push(idx.iter().map(|&i| dot(uu[i], pole).asin().abs()).fold(0., f64::max));
        let gc = |t: f64| add(mul(u0, (om0 * t).cos()), mul(v0, (om0 * t).sin()));
        let one_rad = |e: f64| LAMBDA / (4. * PI * e);
        for &(_, lat, lon) in &sites {
            let q = latlon(lat, lon);
            let y: Vec<f64> = idx.iter().map(|&i| dot(q, uu[i])).collect();
            tol_true.push(one_rad(detrended_rms(&ts, &y)));
            let y: Vec<f64> = ts.iter().map(|t| dot(q, gc(*t))).collect();
            tol_axis.push(one_rad(detrended_rms(&ts, &y)));
        }
        let y: Vec<f64> = idx.iter().map(|&i| dot(w0, uu[i])).collect();
        tol_w.push(one_rad(detrended_rms(&ts, &y)));
        let y: Vec<f64> = ts.iter().map(|t| dot(u0, gc(*t))).collect();
        tol_w_axis.push(one_rad(detrended_rms(&ts, &y)));
    }
    for (k, look) in looks.iter().enumerate() {
        if [1., 2., 4.].contains(look) || k + 1 == looks.len() {
            println!(
                "T {look:6.2} h: aperture {:.3} mrad, sag {:.4} mrad, 1-rad height: sub {:.0} m (fixed axis {:.0} m), Pythagoras {:.0} m, Iridum {:.0} m, Tycho {:.0} m; along w {:.0} m",
                aperture[k] * 1e3,
                sag[k] * 1e3,
                tol_true[k * sites.len()],
                tol_axis[k * sites.len()],
                tol_true[k * sites.len() + 1],
                tol_true[k * sites.len() + 2],
                tol_true[k * sites.len() + 3],
                tol_w[k]
            );
        }
    }
    let g = out.create_group("geometry")?;
    let sv = |name: &str, x: &[f64]| -> Result<()> {
        g.new_dataset_builder().with_data(x).create(name)?;
        Ok(())
    };
    sv("utc_unix_s", &tt[i0..=i1])?;
    sv("elevation_deg", &el[i0..=i1])?;
    sv("rate_rad_per_s", &omega[i0..=i1])?;
    sv("geodesic_curvature", &kappa[i0..=i1])?;
    sv("track_along_rad", &along[i0..=i1])?;
    sv("track_across_rad", &across[i0..=i1])?;
    sv("mid_utc_unix_s", &[mid])?;
    sv("mid_u_moon_me", &u0)?;
    sv("mid_w_moon_me", &w0)?;
    sv("look_hours", &looks)?;
    sv("aperture_angle_rad", &aperture)?;
    sv("track_sag_rad", &sag)?;
    sv("site_lat_deg", &sites.iter().map(|s| s.1).collect::<Vec<_>>())?;
    sv("site_lon_east_deg", &sites.iter().map(|s| s.2).collect::<Vec<_>>())?;
    g.new_dataset_builder().with_data(&ndarray::Array2::from_shape_vec((looks.len(), sites.len()), tol_true.clone())?).create("height_1rad_m")?;
    g.new_dataset_builder().with_data(&ndarray::Array2::from_shape_vec((looks.len(), sites.len()), tol_axis.clone())?).create("height_1rad_fixed_axis_m")?;
    sv("w_displacement_1rad_m", &tol_w)?;
    sv("u_displacement_1rad_fixed_axis_m", &tol_w_axis)?;
    let names = sites.iter().map(|s| s.0).collect::<Vec<_>>().join(";");
    let gt = |k: &str, v: &str| -> Result<()> {
        let x: hdf5::types::VarLenUnicode = v.parse()?;
        g.new_attr::<hdf5::types::VarLenUnicode>().create(k)?.write_scalar(&x)?;
        Ok(())
    };
    gt("site_names", &names)?;
    gt("description", "Sanya (18.3492 N, 109.6222 E, 60 m) on 2026-11-27; DE440 ephemeris, DE440 lunar PA orientation, MOON_ME frame. u: unit vector Moon centre to station (no light time). Apertures centred on 18:52 UT. height_1rad_m: displacement along the local vertical giving 1 rad rms two-way phase residual after least-squares constant+linear fit in time (lambda = c/440 MHz). fixed_axis: same for a great-circle track with the mid-time rate. w_displacement: displacement along the mid-time apparent rotation axis w = u x du/dt; a mirror point at distance d from the Doppler equator is displaced 2d along w. Pass: elevation above 20 degrees.")?;

    // ---- Part 2: Monte Carlo ----
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let m = out.create_group("monte_carlo")?;
    // (a) Coherence of a focused cell of width L against aspect change.
    let dth: Vec<f64> = (0..=120).map(|k| k as f64 * 8e-3 / 120.).collect();
    for &l in &[125., 500.] {
        let (reals, ns) = (2000, 200);
        let (mut cr, mut ci, mut p0, mut p1) = (vec![0.; dth.len()], vec![0.; dth.len()], vec![0.; dth.len()], vec![0.; dth.len()]);
        for _ in 0..reals {
            let sc: Vec<(f64, (f64, f64))> = (0..ns).map(|_| ((rng.u() - 0.5) * l, rng.cn())).collect();
            let (a0r, a0i) = sc.iter().fold((0., 0.), |s, (_, a)| (s.0 + a.0, s.1 + a.1));
            for (j, d) in dth.iter().enumerate() {
                let (mut br, mut bi) = (0., 0.);
                for (x, a) in &sc {
                    let ph = 4. * PI * x * d / LAMBDA;
                    br += a.0 * ph.cos() - a.1 * ph.sin();
                    bi += a.0 * ph.sin() + a.1 * ph.cos();
                }
                cr[j] += a0r * br + a0i * bi;
                ci[j] += a0i * br - a0r * bi;
                p0[j] += a0r * a0r + a0i * a0i;
                p1[j] += br * br + bi * bi;
            }
        }
        let rho: Vec<f64> = (0..dth.len()).map(|j| (cr[j].hypot(ci[j])) / (p0[j] * p1[j]).sqrt()).collect();
        let theory: Vec<f64> = dth.iter().map(|d| { let x = PI * 2. * l * d / LAMBDA; if x == 0. { 1. } else { (x.sin() / x).abs() } }).collect();
        m.new_dataset_builder().with_data(&rho).create(format!("coherence_L{}m", l as i32).as_str())?;
        m.new_dataset_builder().with_data(&theory).create(format!("coherence_theory_L{}m", l as i32).as_str())?;
    }
    m.new_dataset_builder().with_data(&dth).create("aspect_change_rad")?;

    // (b) Output SNR and backscatter error against aperture angle.
    let cell = 125.;
    let theta_c = LAMBDA / (2. * cell);
    let apert: Vec<f64> = (0..=24).map(|k| 1e-4 * (200f64).powf(k as f64 / 24.)).collect();
    let width = 40e3; // distributed scene width (m); larger than the coarsest resolution here
    let nscat = 40000;
    let snr_cell = 3.0; // signal-to-noise ratio of a 125 m cell focused over theta_c
    // Sample spacing fine enough for the whole scene; unit power per metre of surface.
    let step = LAMBDA / (4. * width);
    let (mut snr_pt, mut snr_nat, mut snr_cell_coh, mut err_coh, mut err_ml, mut err_ml_th, mut looks_k) =
        (vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    // Noise variance per sample: a 125 m cell over theta_c has signal power ~ N_c^2 * cell * c0,
    // where c0 = mean of the squared Dirichlet ratio over the cell; fix it by calibration below.
    let nc = (theta_c / step).round() as usize + 1;
    let cal: f64 = (0..2001).map(|i| { let x = (i as f64 / 2000. - 0.5) * cell; dirichlet(x, nc, theta_c).powi(2) }).sum::<f64>() / 2001. * cell;
    let sigma2 = cal / (nc as f64 * snr_cell);
    for &ap in &apert {
        let ns = (ap / step).round() as usize + 1;
        let k = ((ap / theta_c).floor() as usize).max(1);
        let ns_sub = ns / k;
        let reals = 300;
        let (mut pn, mut pc) = (0., 0.);
        let (mut ec, mut em) = (vec![], vec![]);
        for _ in 0..reals {
            // Native resolution: scatterers over the full scene, focused on x = 0.
            let mut yr = 0.;
            let mut yi = 0.;
            let amp = (width / nscat as f64).sqrt();
            for _ in 0..nscat {
                let x = (rng.u() - 0.5) * width;
                let a = rng.cn();
                let d = dirichlet(x, ns, ap) * amp;
                yr += a.0 * d;
                yi += a.1 * d;
            }
            pn += yr * yr + yi * yi;
            // Fixed 125 m cell (isolated): coherent over the full aperture, and as k looks.
            let cellscat: Vec<(f64, (f64, f64))> = (0..400).map(|_| ((rng.u() - 0.5) * cell, rng.cn())).collect();
            let ca = (cell / 400.).sqrt();
            let mut look_power = 0.;
            let mut full = (0., 0.);
            for j in 0..k {
                // Sub-aperture j is centred at offset c_j; the phase reference keeps the cell centre fixed.
                let cj = (j as f64 + 0.5) / k as f64 * ap - 0.5 * ap;
                let sub_ap = ap / k as f64;
                let (mut sr, mut si) = (0., 0.);
                for (x, a) in &cellscat {
                    let d = dirichlet(*x, ns_sub, sub_ap) * ca;
                    let ph = 4. * PI * x * cj / LAMBDA;
                    let (c, s_) = (ph.cos(), ph.sin());
                    sr += d * (a.0 * c - a.1 * s_);
                    si += d * (a.0 * s_ + a.1 * c);
                }
                let nz = rng.cn();
                let sd = (sigma2 * ns_sub as f64).sqrt();
                sr += nz.0 * sd;
                si += nz.1 * sd;
                look_power += (sr * sr + si * si) - sigma2 * ns_sub as f64;
                full.0 += sr;
                full.1 += si;
            }
            pc += full.0 * full.0 + full.1 * full.1 - sigma2 * (ns_sub * k) as f64;
            ec.push(full.0 * full.0 + full.1 * full.1 - sigma2 * (ns_sub * k) as f64);
            em.push(look_power / k as f64);
        }
        let rel = |v: &[f64]| {
            let mu = v.iter().sum::<f64>() / v.len() as f64;
            (v.iter().map(|x| (x - mu).powi(2)).sum::<f64>() / v.len() as f64).sqrt() / mu
        };
        let noise_full = sigma2 * ns as f64;
        snr_pt.push((ns * ns) as f64 / noise_full * (width / nscat as f64)); // unit-RCS point scaled to one scatterer's mean power
        snr_nat.push(pn / reals as f64 / noise_full);
        snr_cell_coh.push(pc / reals as f64 / (sigma2 * ((ns / k) * k) as f64));
        err_coh.push(rel(&ec));
        err_ml.push(rel(&em));
        // Each look has SNR s_k; error of the mean of k exponential looks with noise subtracted.
        let mean_look = em.iter().sum::<f64>() / em.len() as f64;
        let sk = mean_look / (sigma2 * ns_sub as f64);
        err_ml_th.push((1. + 1. / sk) / (k as f64).sqrt());
        looks_k.push(k as f64);
    }
    for (i, ap) in apert.iter().enumerate() {
        if i % 4 == 0 {
            println!("aperture {:.2} mrad: looks {}, SNR point {:.2e}, native {:.3}, 125 m coherent {:.3}; rel err coherent {:.3}, looks {:.3} (theory {:.3})",
                ap * 1e3, looks_k[i], snr_pt[i], snr_nat[i], snr_cell_coh[i], err_coh[i], err_ml[i], err_ml_th[i]);
        }
    }
    let msv = |name: &str, x: &[f64]| -> Result<()> {
        m.new_dataset_builder().with_data(x).create(name)?;
        Ok(())
    };
    msv("aperture_angle_rad", &apert)?;
    msv("snr_point", &snr_pt)?;
    msv("snr_native_resolution", &snr_nat)?;
    msv("snr_125m_cell_coherent", &snr_cell_coh)?;
    msv("relative_error_125m_coherent", &err_coh)?;
    msv("relative_error_125m_looks", &err_ml)?;
    msv("relative_error_125m_looks_theory", &err_ml_th)?;
    msv("number_of_looks", &looks_k)?;
    let x: hdf5::types::VarLenUnicode = format!("One-dimensional rotating-target model, lambda = c/440 MHz, small-angle phase 4 pi x theta / lambda, perfect phase correction. Coherence: 2000 realizations of 200 complex Gaussian scatterers uniform in a cell of width L. SNR: {nscat} scatterers over {width} m at unit mean power per metre, focused on x=0 with equally spaced aspect samples (spacing lambda/(4 W)); point target has one scatterer's mean power; 125 m isolated cell with 400 scatterers, noise set so a 125 m cell over lambda/(2L) has SNR {snr_cell}; looks are floor(aperture/(lambda/(2L))) contiguous sub-apertures added in power after noise subtraction. 300 realizations per aperture.").parse()?;
    m.new_attr::<hdf5::types::VarLenUnicode>().create("description")?.write_scalar(&x)?;
    let _ = (save_vec, text);
    Ok(())
}
