//! Geometry shared by the opposite-hemisphere leakage tools: the turning Doppler-equator plane,
//! patch cells, mirror points on the terrain and lon/lat rasters.
#![allow(dead_code)]
use anyhow::Result;
use lunar_sar::{terrain::Terrain, *};

#[path = "../patch_support/frame.rs"]
#[allow(dead_code)]
mod frame;
use frame::Frame;

pub const R: f64 = 1737.4;
/// Radar wavelength (m), 440 MHz.
pub const LAMBDA: f64 = 299_792_458. / 440e6;
pub const EPOCH: &str = "2026-11-27T16:51:58.952250Z";

pub type V = [f64; 3];
pub fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V, b: V) -> V {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
pub fn unit(a: V) -> V {
    let n = dot(a, a).sqrt();
    a.map(|x| x / n)
}

/// Moon-fixed line of sight from the 10-minute mid-block frames, Catmull-Rom interpolated.
pub struct View {
    pub u: Vec<V>,
}
impl View {
    pub fn open(path: &str) -> Result<Self> {
        let u = read_vec(&hdf5::File::open(path)?, "mid_frames")?
            .chunks_exact(36)
            .map(|v| unit(Frame { data: v.try_into().unwrap() }.view()))
            .collect();
        Ok(View { u })
    }
    pub fn at(&self, t: f64) -> V {
        // Midpoints at 300 + 600 i s; beyond the first and last midpoint the end segments are
        // extrapolated (f outside 0..1), so the derivative stays finite over the whole night.
        let n = self.u.len();
        let x = t / 600. - 0.5;
        let i = (x.floor().max(0.) as usize).min(n - 2);
        let f = x - i as f64;
        let g = |k: i64| self.u[k.clamp(0, n as i64 - 1) as usize];
        let (p0, p1, p2, p3) = (g(i as i64 - 1), g(i as i64), g(i as i64 + 1), g(i as i64 + 2));
        let (f2, f3) = (f * f, f * f * f);
        unit([0, 1, 2].map(|k| {
            0.5 * (2. * p1[k] + (-p0[k] + p2[k]) * f + (2. * p0[k] - 5. * p1[k] + 4. * p2[k] - p3[k]) * f2 + (-p0[k] + 3. * p1[k] - 3. * p2[k] + p3[k]) * f3)
        }))
    }
    /// Unit apparent rotation axis at t (seconds after the epoch).
    pub fn axis(&self, t: f64) -> V {
        let (a, b) = (self.at(t - 1.), self.at(t + 1.));
        let u = self.at(t);
        unit(cross(u, [0, 1, 2].map(|k| (b[k] - a[k]) / 2.)))
    }
}

pub struct Patch {
    pub looks: usize,
    pub n: usize,
    pub p: Vec<f64>,
    pub east: Vec<f64>,
    pub up: V,
    pub eb: V,
    pub nb: V,
    pub times: Vec<(f64, f64)>, // look start/end, seconds after the epoch
}
impl Patch {
    pub fn open(path: &str, epoch: f64) -> Result<Self> {
        let h = hdf5::File::open(path)?;
        let ds = h.dataset("normalized_look_power")?;
        let s = ds.shape();
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        let (lo, la) = (c[0].to_radians(), c[1].to_radians());
        Ok(Patch {
            looks: s[0],
            n: s[1],
            p: ds.read_raw::<f64>()?,
            east: read_vec(&h, "east_km")?,
            up: [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
            eb: [-lo.sin(), lo.cos(), 0.],
            nb: [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
            times: read_vec(&h, "utc_look_start_end_s")?.chunks_exact(2).map(|w| (w[0] - epoch, w[1] - epoch)).collect(),
        })
    }
    /// Unit vector of patch cell (i, j) (azimuthal-equidistant offsets on the sphere).
    pub fn point(&self, i: usize, j: usize) -> V {
        let (x, y) = (self.east[i], self.east[j]);
        let r = x.hypot(y);
        let th = r / R;
        let sc = if r > 0. { th.sin() / r } else { 0. };
        [0, 1, 2].map(|k| th.cos() * self.up[k] + sc * (x * self.eb[k] + y * self.nb[k]))
    }
}

/// Hann time samples of a look: (time, weight).
pub fn samples(t0: f64, t1: f64, m: usize) -> Vec<(f64, f64)> {
    (0..m)
        .map(|j| {
            let f = (j as f64 + 0.5) / m as f64;
            (t0 + f * (t1 - t0), 0.5 - 0.5 * (std::f64::consts::TAU * f).cos())
        })
        .collect()
}

pub fn reflect(q: V, w: V) -> V {
    let d = dot(q, w);
    [0, 1, 2].map(|k| q[k] - 2. * d * w[k])
}

/// The surface point with the delay and Doppler of x in the look whose plane normal is w.
pub fn mirror_on(x: V, w: V, terrain: Option<&Terrain>) -> V {
    let m = reflect(x, w);
    let Some(t) = terrain else { return m };
    let c = dot(m, w);
    let mm = dot(m, m);
    let mut p = m;
    for _ in 0..2 {
        let r = dot(t.point(p), t.point(p)).sqrt();
        let disc = c * c - mm + r * r;
        if disc < 0. {
            return m;
        }
        let (s1, s2) = (-c + disc.sqrt(), -c - disc.sqrt());
        let s = if s1.abs() < s2.abs() { s1 } else { s2 };
        p = [0, 1, 2].map(|k| m[k] + s * w[k]);
    }
    p
}

pub fn lonlat(q: V) -> (f64, f64) {
    let r = dot(q, q).sqrt();
    (q[1].atan2(q[0]).to_degrees(), (q[2] / r).clamp(-1., 1.).asin().to_degrees())
}

pub struct Raster {
    pub lin: Vec<f32>,
    pub nx: usize,
    pub ny: usize,
    pub lon0: f64,
    pub top: f64,
    pub ppd: f64,
}
impl Raster {
    pub fn open(path: &str) -> Result<Self> {
        let h = hdf5::File::open(path)?;
        let ds = h.dataset("power_db")?;
        let s = ds.shape();
        let db = ds.read_raw::<f32>()?;
        let lr = read_vec(&h, "lon_range_deg")?;
        let br = read_vec(&h, "lat_range_deg").unwrap_or(vec![-90., 90.]);
        Ok(Raster {
            lin: db.iter().map(|v| if v.is_finite() { 10f32.powf(v / 10.) } else { 0. }).collect(),
            nx: s[1],
            ny: s[0],
            lon0: lr[0],
            top: br[1],
            ppd: read_vec(&h, "pixels_per_degree")?[0],
        })
    }
    /// Separable Gaussian smoothing of the linear map with standard deviation km (longitude
    /// pixels scaled by the cosine of the latitude of each row).
    pub fn smooth(&mut self, km: f64) {
        let (nx, ny) = (self.nx, self.ny);
        let pix_km = R * std::f64::consts::PI / 180. / self.ppd;
        let threads = std::thread::available_parallelism().map(|v| v.get()).unwrap_or(8);
        let kernel = |sig: f64| -> Vec<f32> {
            let h = (3. * sig).ceil().max(1.) as i64;
            (-h..=h).map(|i| (-0.5 * (i as f64 / sig).powi(2)).exp() as f32).collect()
        };
        // Along longitude, per row.
        let src = self.lin.clone();
        let rows = ny.div_ceil(threads);
        let top = self.top;
        let ppd = self.ppd;
        std::thread::scope(|s| {
            for (c, ch) in self.lin.chunks_mut(rows * nx).enumerate() {
                let src = &src;
                s.spawn(move || {
                    for (jj, row) in ch.chunks_mut(nx).enumerate() {
                        let j = c * rows + jj;
                        let lat = (top - (j as f64 + 0.5) / ppd).to_radians();
                        let sig = (km / (pix_km * lat.cos().max(0.05))).min(nx as f64 / 4.);
                        let k = kernel(sig);
                        let h = (k.len() / 2) as i64;
                        let line = &src[j * nx..(j + 1) * nx];
                        for (i, v) in row.iter_mut().enumerate() {
                            let (mut a, mut w) = (0f32, 0f32);
                            for (q, kq) in k.iter().enumerate() {
                                let ii = i as i64 + q as i64 - h;
                                if ii >= 0 && (ii as usize) < nx {
                                    a += kq * line[ii as usize];
                                    w += kq;
                                }
                            }
                            *v = if w > 0. { a / w } else { 0. };
                        }
                    }
                });
            }
        });
        // Along latitude, per column block.
        let src = self.lin.clone();
        let k = kernel(km / pix_km);
        let h = (k.len() / 2) as i64;
        let rows = ny.div_ceil(threads);
        std::thread::scope(|s| {
            for (c, ch) in self.lin.chunks_mut(rows * nx).enumerate() {
                let (src, k) = (&src, &k);
                s.spawn(move || {
                    for (jj, row) in ch.chunks_mut(nx).enumerate() {
                        let j = (c * rows + jj) as i64;
                        for (i, v) in row.iter_mut().enumerate() {
                            let (mut a, mut w) = (0f32, 0f32);
                            for (q, kq) in k.iter().enumerate() {
                                let jq = j + q as i64 - h;
                                if jq >= 0 && (jq as usize) < ny {
                                    a += kq * src[jq as usize * nx + i];
                                    w += kq;
                                }
                            }
                            *v = if w > 0. { a / w } else { 0. };
                        }
                    }
                });
            }
        });
    }
    pub fn at(&self, lon: f64, lat: f64) -> f64 {
        let lon = (lon - self.lon0).rem_euclid(360.);
        let (fx, fy) = (lon * self.ppd - 0.5, (self.top - lat) * self.ppd - 0.5);
        if fx < 0. || fy < 0. || fx >= (self.nx - 1) as f64 || fy >= (self.ny - 1) as f64 {
            return 0.;
        }
        let (i, j) = (fx as usize, fy as usize);
        let (tx, ty) = (fx - i as f64, fy - j as f64);
        let g = |a: usize, b: usize| self.lin[b * self.nx + a] as f64;
        g(i, j) * (1. - tx) * (1. - ty) + g(i + 1, j) * tx * (1. - ty) + g(i, j + 1) * (1. - tx) * ty + g(i + 1, j + 1) * tx * ty
    }
}
