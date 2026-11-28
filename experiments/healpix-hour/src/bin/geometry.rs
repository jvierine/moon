// Native Rust calls to the NAIF CSPICE C library. No Python runtime.
use anyhow::{ensure, Result};
use libloading::Library;
use lunar_sar::*;
use std::{ffi::CString, path::Path};
type V = [f64; 3];
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, k: f64) -> V {
    [a[0] * k, a[1] * k, a[2] * k]
}
fn norm(a: V) -> f64 {
    a.iter().map(|v| v * v).sum::<f64>().sqrt()
}
struct Spice {
    lib: Library,
    site: V,
}
impl Spice {
    fn check(&self) -> Result<()> {
        unsafe {
            let failed: libloading::Symbol<unsafe extern "C" fn() -> i32> =
                self.lib.get(b"failed_c")?;
            if failed() != 0 {
                let mut msg = [0i8; 2048];
                let get: libloading::Symbol<unsafe extern "C" fn(*const i8, i32, *mut i8)> =
                    self.lib.get(b"getmsg_c")?;
                get(CString::new("LONG")?.as_ptr(), 2048, msg.as_mut_ptr());
                anyhow::bail!(
                    "CSPICE: {}",
                    std::ffi::CStr::from_ptr(msg.as_ptr()).to_string_lossy()
                )
            }
        }
        Ok(())
    }
    fn new(lib: &str, kernels: &Path) -> Result<Self> {
        let s = Self {
            lib: unsafe { Library::new(lib)? },
            site: [0.; 3],
        };
        unsafe {
            let action: libloading::Symbol<unsafe extern "C" fn(*const i8, i32, *mut i8)> =
                s.lib.get(b"erract_c")?;
            let mut ret = CString::new("RETURN")?.into_bytes_with_nul();
            action(
                CString::new("SET")?.as_ptr(),
                0,
                ret.as_mut_ptr() as *mut i8,
            );
            for name in [
                "naif0012.tls",
                "pck00011.tpc",
                "de440s.bsp",
                "earth_latest_high_prec.bpc",
                "moon_pa_de440_200625.bpc",
                "moon_de440_250416.tf",
            ] {
                let f: libloading::Symbol<unsafe extern "C" fn(*const i8)> =
                    s.lib.get(b"furnsh_c")?;
                f(CString::new(kernels.join(name).to_string_lossy().as_bytes())?.as_ptr());
                s.check()?;
            }
        }
        let lat = 18.3492f64.to_radians();
        let lon = 109.6222f64.to_radians();
        let e2 = (1. / 298.257223563) * (2. - 1. / 298.257223563);
        let n = 6378.137 / (1. - e2 * lat.sin().powi(2)).sqrt();
        Ok(Self {
            lib: s.lib,
            site: [
                (n + 0.060) * lat.cos() * lon.cos(),
                (n + 0.060) * lat.cos() * lon.sin(),
                (n * (1. - e2) + 0.060) * lat.sin(),
            ],
        })
    }
    fn et(&self, t: f64) -> Result<f64> {
        let st = chrono::DateTime::from_timestamp(t.floor() as i64, ((t - t.floor()) * 1e9) as u32)
            .unwrap()
            .format("%Y-%m-%dT%H:%M:%S%.6f")
            .to_string();
        let mut et = 0.;
        unsafe {
            let f: libloading::Symbol<unsafe extern "C" fn(*const i8, *mut f64)> =
                self.lib.get(b"str2et_c")?;
            f(CString::new(st)?.as_ptr(), &mut et)
        }
        self.check()?;
        Ok(et)
    }
    fn position(&self, target: &str, t: f64) -> Result<V> {
        let mut state = [0.; 6];
        let mut lt = 0.;
        unsafe {
            let f: libloading::Symbol<
                unsafe extern "C" fn(
                    *const i8,
                    f64,
                    *const i8,
                    *const i8,
                    *const i8,
                    *mut f64,
                    *mut f64,
                ),
            > = self.lib.get(b"spkezr_c")?;
            f(
                CString::new(target)?.as_ptr(),
                t,
                CString::new("J2000")?.as_ptr(),
                CString::new("NONE")?.as_ptr(),
                CString::new("SOLAR SYSTEM BARYCENTER")?.as_ptr(),
                state.as_mut_ptr(),
                &mut lt,
            );
        }
        self.check()?;
        Ok([state[0], state[1], state[2]])
    }
    fn rotate(&self, from: &str, to: &str, t: f64, v: V) -> Result<V> {
        let mut m = [0.; 9];
        unsafe {
            let f: libloading::Symbol<unsafe extern "C" fn(*const i8, *const i8, f64, *mut f64)> =
                self.lib.get(b"pxform_c")?;
            f(
                CString::new(from)?.as_ptr(),
                CString::new(to)?.as_ptr(),
                t,
                m.as_mut_ptr(),
            );
        }
        self.check()?;
        Ok([
            m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
            m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
            m[6] * v[0] + m[7] * v[1] + m[8] * v[2],
        ])
    }
    fn site(&self, t: f64) -> Result<V> {
        Ok(add(
            self.position("EARTH", t)?,
            self.rotate("ITRF93", "J2000", t, self.site)?,
        ))
    }
    fn surface(&self, t: f64, xyz: V) -> Result<f64> {
        let rx = self.site(t)?;
        let mut tb = t - 1.2;
        let mut target = [0.; 3];
        let mut down = 0.;
        for _ in 0..5 {
            target = add(
                self.position("MOON", tb)?,
                self.rotate("MOON_ME", "J2000", tb, xyz)?,
            );
            down = norm(sub(rx, target)) / LIGHT;
            tb = t - down;
        }
        let mut tx = tb - 1.2;
        let mut up = 0.;
        for _ in 0..5 {
            up = norm(sub(self.site(tx)?, target)) / LIGHT;
            tx = tb - up;
        }
        Ok(down + up)
    }
    fn echo(&self, t: f64, kind: i32) -> Result<f64> {
        let rx = self.site(t)?;
        let mut tb = t - 1.2;
        let mut target = [0.; 3];
        let r = 1737.4;
        let mut down = 0.;
        for _ in 0..5 {
            let moon = self.position("MOON", tb)?;
            let v = sub(rx, moon);
            let d = norm(v);
            let u = mul(v, 1. / d);
            target = match kind {
                1 => add(moon, mul(u, r)),
                2 => {
                    let q = [u[1], -u[0], 0.];
                    add(
                        add(moon, mul(u, r * r / d)),
                        mul(q, r * (1. - (r / d).powi(2)).sqrt() / norm(q)),
                    )
                }
                _ => moon,
            };
            down = norm(sub(rx, target)) / LIGHT;
            tb = t - down;
        }
        let mut tx = tb - 1.2;
        let mut up = 0.;
        for _ in 0..5 {
            up = norm(sub(self.site(tx)?, target)) / LIGHT;
            tx = tb - up;
        }
        Ok(down + up)
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let lib = a
        .get(2)
        .map(String::as_str)
        .unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib");
    let s = Spice::new(lib, &p.join("kernels"))?;
    let inv: Vec<Entry> = serde_json::from_slice(&std::fs::read(p.join("inventory-rust.json"))?)?;
    let start = inv
        .iter()
        .map(|e| e.first.utc)
        .fold(f64::INFINITY, f64::min);
    let end = inv
        .iter()
        .map(|e| e.last.utc)
        .fold(f64::NEG_INFINITY, f64::max);
    let n = ((end - start) / 5.).ceil() as usize + 1;
    let (mut ts, mut near, mut center, mut limb, mut fd, mut ipps, mut fronts, mut ends) = (
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
    );
    for i in 0..n {
        let t = start + (end - start) * i as f64 / (n - 1) as f64;
        let et = s.et(t)?;
        let a = s.echo(et, 1)?;
        let b = s.echo(et, 2)?;
        let cc = s.echo(et, 0)?;
        ensure!(a < b && b < cc && cc < 3., "lunar delays invariant");
        let row = inv
            .iter()
            .min_by(|x, y| {
                let d = |e: &Entry| (e.first.utc - t).max(0.).max(t - e.last.utc);
                d(x).total_cmp(&d(y))
            })
            .unwrap();
        ts.push(t);
        near.push(a);
        center.push(cc);
        limb.push(b);
        fd.push(-440e6 * (s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?));
        ipps.push(row.first.ipp_us * 1e-6);
        fronts.push(row.first.front_us * 1e-6);
        ends.push(row.first.front_us * 1e-6 + row.first.ns as f64 / row.first.fs);
    }
    let f = hdf5::File::create(p.join("geometry-rust.h5"))?;
    for (k, v) in [
        ("utc_s", ts),
        ("near_delay_s", near),
        ("center_delay_s", center),
        ("limb_delay_s", limb),
        ("doppler_hz", fd),
        ("ipp_s", ipps),
        ("gate_start_s", fronts),
        ("gate_end_s", ends),
    ] {
        save_vec(&f, k, &v)?;
    }
    text(&f, "implementation", include_str!("geometry.rs"))?;
    text(&f,"station","WGS84 18.3492 N, 109.6222 E, assumed ellipsoid height 60 m; GPX loop confirms horizontal position")?;
    text(&f,"model","DE440s; DE440 lunar binary PCK and MOON_ME frame; high-precision ITRF93 Earth PCK; 1737.4 km sphere, no DEM; independent uplink/downlink light time")?;
    text(
        &f,
        "frequency_sign",
        "positive Doppler approaching; -440MHz*d(two-way delay)/dt",
    )?;
    println!(
        "Rust CSPICE geometry: {} to {}; {n} samples",
        stamp(start),
        stamp(end)
    );
    if !p.join("profiles-rust/064.h5").exists() {
        return Ok(());
    }
    let ph = hdf5::File::open(p.join("profiles-rust/064.h5"))?;
    let pt = read_vec(&ph, "utc_s")?;
    let mid = pt.iter().sum::<f64>() / pt.len() as f64;
    let et = s.et(mid)?;
    let moon = s.position("MOON", et - 1.2)?;
    let view = s.rotate("J2000", "MOON_ME", et - 1.2, sub(s.site(et)?, moon))?;
    let near = s.echo(et, 1)?;
    let rate = s.echo(et + 0.5, 0)? - s.echo(et - 0.5, 0)?;
    let mut la = vec![];
    let mut lo = vec![];
    let mut rr = vec![];
    let mut dd = vec![];
    for lat in (-88..=88).step_by(2) {
        for lon in (-180..=180).step_by(2) {
            let a = (lat as f64).to_radians();
            let b = (lon as f64).to_radians();
            let xyz = mul([a.cos() * b.cos(), a.cos() * b.sin(), a.sin()], 1737.4);
            la.push(lat as f64);
            lo.push(lon as f64);
            if xyz
                .iter()
                .zip(sub(view, xyz))
                .map(|(a, b)| a * b)
                .sum::<f64>()
                <= 0.
            {
                rr.push(f64::NAN);
                dd.push(f64::NAN);
                continue;
            }
            rr.push((s.surface(et, xyz)? - near) * LIGHT / 2.);
            dd.push(-440e6 * (s.surface(et + 0.5, xyz)? - s.surface(et - 0.5, xyz)? - rate));
        }
    }
    let h = hdf5::File::create(p.join("lunar-mapping-rust.h5"))?;
    for (k, v) in [
        ("latitude_deg", la),
        ("longitude_east_deg", lo),
        ("range_km", rr),
        ("doppler_hz", dd),
    ] {
        h.new_dataset::<f64>()
            .shape((89, 181))
            .create(k)?
            .write_raw(&v)?;
    }
    text(&h,"frame","MOON_ME; east-positive longitude; DE440 lunar orientation; spherical 1737.4 km radius; no DEM")?;
    text(
        &h,
        "doppler",
        "relative to Moon-centre bulk Doppler at 440 MHz; positive approaching",
    )?;
    save_vec(&h, "utc_s", &[mid])?;
    text(&h, "implementation", include_str!("geometry.rs"))?;
    Ok(())
}
