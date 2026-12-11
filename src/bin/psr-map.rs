//! Permanently shadowed regions on a Lambert azimuthal equal-area map grid from LOLA terrain.
//!
//! psr-map OUT_H5 SUN_ENVELOPE_H5 LON0 LAT0 HALF_KM PIXEL_KM I0 J0 NI NJ [--max-km D] [--threads N]
//!
//! The grid is the fast-mosaic layout (centre LON0/LAT0, half width HALF_KM, PIXEL_KM pixels);
//! only pixel columns I0..I0+NI and rows J0..J0+NJ are computed. LOLA_DEM_DIR selects the terrain.
//! For every pixel the terrain horizon (elevation angle above the plane normal to the local radial)
//! is traced in 1-degree azimuth steps out to D km (default 300) along great circles, with the
//! lunar curvature carried by the terrain points themselves. Sun directions come from the CSPICE
//! envelope written by sun-envelope: for every 0.25-degree sub-solar longitude bin, the most
//! southern and most northern sub-solar latitudes over a full lunar precession cycle, which bound
//! the solar elevation reachable at any azimuth. A pixel is permanently shadowed when the upper solar limb (0.267 degrees above the
//! centre) never clears the horizon. sun_margin_deg is the largest (limb elevation - horizon) over
//! all solar positions: negative inside permanent shadow.
use anyhow::{ensure, Result};
use lunar_sar::terrain::Terrain;
use lunar_sar::{save_vec, text};
use std::path::PathBuf;

const R: f64 = 1737.4;
const NAZ: usize = 360;

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 11, "psr-map OUT_H5 SUN_ENVELOPE_H5 LON0 LAT0 HALF_KM PIXEL_KM I0 J0 NI NJ [--max-km D] [--threads N]");
    let out = PathBuf::from(&a[1]);
    let env = hdf5::File::open(&a[2])?;
    let p: Vec<f64> = a[3..11].iter().map(|v| v.parse()).collect::<Result<_, _>>()?;
    let (lon0, lat0, half, px) = (p[0].to_radians(), p[1].to_radians(), p[2], p[3]);
    let (i0, j0, ni, nj) = (p[4] as usize, p[5] as usize, p[6] as usize, p[7] as usize);
    let (mut max_km, mut threads) = (300., std::thread::available_parallelism().map(|n| n.get()).unwrap_or(4));
    let mut k = 11;
    while k < a.len() {
        match a[k].as_str() {
            "--max-km" => max_km = a[k + 1].parse()?,
            "--threads" => threads = a[k + 1].parse()?,
            v => anyhow::bail!("unrecognised argument {v}"),
        }
        k += 2;
    }
    let dir = PathBuf::from(std::env::var("LOLA_DEM_DIR").map_err(|_| anyhow::anyhow!("LOLA_DEM_DIR is required"))?);
    let terrain = Terrain::open(&dir)?;
    let c0 = [lat0.cos() * lon0.cos(), lat0.cos() * lon0.sin(), lat0.sin()];
    let e0 = [-lon0.sin(), lon0.cos(), 0.];
    let n0 = [-lat0.sin() * lon0.cos(), -lat0.sin() * lon0.sin(), lat0.cos()];
    // Sun directions in the Moon-fixed frame at the CSPICE extreme sub-solar latitudes.
    let limb = 0.267f64.to_radians();
    let blon: Vec<f64> = env.dataset("bin_centre_lon_deg")?.read_raw()?;
    let mut suns: Vec<[f64; 3]> = Vec::new();
    for key in ["min_subsolar_lat_deg", "max_subsolar_lat_deg"] {
        let lat: Vec<f64> = env.dataset(key)?.read_raw()?;
        for (lo, la) in blon.iter().zip(&lat) {
            let (l, d) = (lo.to_radians(), la.to_radians());
            suns.push([d.cos() * l.cos(), d.cos() * l.sin(), d.sin()]);
        }
    }
    let npx = ni * nj;
    let mut margin = vec![f64::NAN; npx];
    let mut horizon_max = vec![f64::NAN; npx];
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results = std::sync::Mutex::new(Vec::<(usize, f64, f64)>::new());
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| {
                let mut local = Vec::new();
                let mut h = [0f64; NAZ + 1];
                loop {
                    let idx = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if idx >= npx {
                        break;
                    }
                    let (jj, ii) = (idx / ni, idx % ni);
                    let x = -half + ((i0 + ii) as f64 + 0.5) * px;
                    let y = -half + ((j0 + jj) as f64 + 0.5) * px;
                    let rho = (x * x + y * y).sqrt();
                    let cc = 2. * (rho / (2. * R)).asin();
                    let (ux, uy) = if rho > 1e-12 { (x / rho, y / rho) } else { (0., 0.) };
                    let q = [0, 1, 2].map(|m| cc.cos() * c0[m] + cc.sin() * (ux * e0[m] + uy * n0[m]));
                    let p0 = terrain.point(q);
                    let up = unit(p0);
                    let east = unit(cross([0., 0., 1.], up));
                    let north = cross(up, east);
                    // Horizon elevation in every azimuth (clockwise from north).
                    for (ia, hv) in h.iter_mut().take(NAZ).enumerate() {
                        let az = (ia as f64).to_radians();
                        let t = [0, 1, 2].map(|m| az.cos() * north[m] + az.sin() * east[m]);
                        let mut best = -std::f64::consts::FRAC_PI_2;
                        let mut d = 0.2;
                        while d < max_km {
                            let g = d / R;
                            let qq = [0, 1, 2].map(|m| g.cos() * up[m] + g.sin() * t[m]);
                            let pp = terrain.point(qq);
                            let v = [pp[0] - p0[0], pp[1] - p0[1], pp[2] - p0[2]];
                            let el = (dot(v, up) / dot(v, v).sqrt()).asin();
                            if el > best {
                                best = el;
                            }
                            d += (0.015 * d).max(0.2);
                        }
                        *hv = best;
                    }
                    h[NAZ] = h[0];
                    let mut m = f64::NEG_INFINITY;
                    for sv in &suns {
                        let el = dot(*sv, up).asin();
                        if el + limb < -0.1 {
                            continue;
                        }
                        let az = dot(*sv, east).atan2(dot(*sv, north)).to_degrees().rem_euclid(360.);
                        let ia = az.floor() as usize;
                        let f = az - ia as f64;
                        let hz = h[ia] * (1. - f) + h[ia + 1] * f;
                        m = m.max(el + limb - hz);
                    }
                    let hmax = h[..NAZ].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    local.push((idx, m.to_degrees(), hmax.to_degrees()));
                }
                results.lock().unwrap().extend(local);
            });
        }
    });
    for (idx, m, hm) in results.into_inner().unwrap() {
        margin[idx] = m;
        horizon_max[idx] = hm;
    }
    let psr: Vec<f64> = margin.iter().map(|m| if *m < 0. { 1. } else { 0. }).collect();
    let f = hdf5::File::create(&out)?;
    f.new_dataset::<f64>().shape((nj, ni)).create("sun_margin_deg")?.write_raw(&margin)?;
    f.new_dataset::<f64>().shape((nj, ni)).create("permanent_shadow")?.write_raw(&psr)?;
    f.new_dataset::<f64>().shape((nj, ni)).create("max_horizon_deg")?.write_raw(&horizon_max)?;
    save_vec(&f, "centre_lon_lat_deg", &[p[0], p[1]])?;
    save_vec(&f, "half_width_km", &[half])?;
    save_vec(&f, "pixel_km", &[px])?;
    save_vec(&f, "first_column_row", &[i0 as f64, j0 as f64])?;
    save_vec(&f, "max_horizon_distance_km", &[max_km])?;
    text(&f, "terrain_label", &terrain.label)?;
    text(&f, "sun_envelope", &env.attr("method")?.read_scalar::<hdf5::types::VarLenUnicode>()?.to_string())?;
    text(&f, "method", "Horizon traced from each LOLA surface point in 1-degree azimuth steps (great-circle samples every max(0.2 km, 1.5 percent of distance) to max_horizon_distance_km); the Sun at the CSPICE extreme sub-solar latitudes of every 0.25-degree sub-solar longitude bin over a full precession cycle; permanent shadow where the upper solar limb (0.267 degrees) never clears the horizon. Layout as fast-mosaic: x = -half + (i + 0.5) pixel, y = -half + (j + 0.5) pixel for columns i and rows j counted from first_column_row.")?;
    let n = psr.iter().filter(|v| **v > 0.).count();
    println!("{} of {} pixels permanently shadowed ({:.1} km2)", n, npx, n as f64 * px * px);
    Ok(())
}
