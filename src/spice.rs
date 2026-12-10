// Native Rust calls to the NAIF CSPICE C library. No Python runtime.
use crate::*;
use anyhow::Result;
use libloading::Library;
use std::{ffi::CString, path::Path};
pub type V = [f64; 3];
pub fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub fn mul(a: V, k: f64) -> V {
    [a[0] * k, a[1] * k, a[2] * k]
}
pub fn norm(a: V) -> f64 {
    a.iter().map(|v| v * v).sum::<f64>().sqrt()
}
pub struct Spice {
    lib: Library,
    /// Transmitter (ITRF93, km); also the receiver unless `rx` is set.
    site: V,
    /// Separate receiver for bistatic links (ITRF93, km).
    rx: Option<V>,
}
/// Geodetic WGS84 latitude, longitude (degrees) and height (km) to ITRF93 (km).
pub fn geodetic(lat_deg: f64, lon_deg: f64, h_km: f64) -> V {
    let (lat, lon) = (lat_deg.to_radians(), lon_deg.to_radians());
    let e2 = (1. / 298.257223563) * (2. - 1. / 298.257223563);
    let n = 6378.137 / (1. - e2 * lat.sin().powi(2)).sqrt();
    [(n + h_km) * lat.cos() * lon.cos(), (n + h_km) * lat.cos() * lon.sin(), (n * (1. - e2) + h_km) * lat.sin()]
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
    pub fn new(lib: &str, kernels: &Path, spk: &str) -> Result<Self> {
        let s = Self {
            lib: unsafe { Library::new(lib)? },
            site: [0.; 3],
            rx: None,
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
                spk,
                if kernels.join("earth_focus_20261128.bpc").exists() {
                    "earth_focus_20261128.bpc"
                } else {
                    "earth_latest_high_prec.bpc"
                },
                "moon_pa_de440_200625.bpc",
                "moon_de440_250416.tf",
            ] {
                let f: libloading::Symbol<unsafe extern "C" fn(*const i8)> =
                    s.lib.get(b"furnsh_c")?;
                f(CString::new(kernels.join(name).to_string_lossy().as_bytes())?.as_ptr());
                s.check()?;
            }
        }
        Ok(Self { lib: s.lib, site: geodetic(18.3492, 109.6222, 0.060), rx: None })
    }
    pub fn et(&self, t: f64) -> Result<f64> {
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
    pub fn position(&self, target: &str, t: f64) -> Result<V> {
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
    pub fn rotate(&self, from: &str, to: &str, t: f64, v: V) -> Result<V> {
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
    /// Use a separate receiver (bistatic link); the transmitter stays at the constructor's site.
    pub fn with_receiver(mut self, itrf: V) -> Self {
        self.rx = Some(itrf);
        self
    }
    /// Transmitter position (J2000, solar-system barycentre, km).
    pub fn site(&self, t: f64) -> Result<V> {
        Ok(add(
            self.position("EARTH", t)?,
            self.rotate("ITRF93", "J2000", t, self.site)?,
        ))
    }
    /// Receiver position (J2000, solar-system barycentre, km).
    pub fn rx_site(&self, t: f64) -> Result<V> {
        Ok(add(
            self.position("EARTH", t)?,
            self.rotate("ITRF93", "J2000", t, self.rx.unwrap_or(self.site))?,
        ))
    }
    pub fn surface(&self, t: f64, xyz: V) -> Result<f64> {
        let rx = self.rx_site(t)?;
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
    pub fn echo(&self, t: f64, kind: i32) -> Result<f64> {
        let rx = self.rx_site(t)?;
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
