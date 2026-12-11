//! Envelope of Sun directions in the Moon_ME frame from CSPICE ephemerides.
//!
//! sun-envelope KERNEL_DIR OUT_H5 START_UTC_S END_UTC_S STEP_S [CSPICE_LIB]
//!
//! The geometric Moon-to-Sun direction (DE440 SPK, DE440 lunar orientation) is rotated from J2000
//! into MOON_ME at every step. For each 0.25-degree bin of sub-solar longitude the most southern
//! and most northern sub-solar latitudes are kept: at any surface azimuth the highest attainable
//! solar elevation is reached at one of these extremes. Light time and aberration (about 20
//! arcseconds) are neglected.
use anyhow::{ensure, Result};
use lunar_sar::spice::Spice;
use lunar_sar::{save_vec, text};
use std::path::Path;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 6, "sun-envelope KERNEL_DIR OUT_H5 START_UTC_S END_UTC_S STEP_S [CSPICE_LIB]");
    let lib = a.get(6).cloned().unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib".into());
    let s = Spice::new(&lib, Path::new(&a[1]), "de440s.bsp")?;
    let (t0, t1, dt): (f64, f64, f64) = (a[3].parse()?, a[4].parse()?, a[5].parse()?);
    let nb = 1440;
    let mut lo = vec![f64::INFINITY; nb];
    let mut hi = vec![f64::NEG_INFINITY; nb];
    let mut n = 0usize;
    let mut t = t0;
    while t <= t1 {
        let et = s.et(t)?;
        let sun = s.position("SUN", et)?;
        let moon = s.position("MOON", et)?;
        let d = s.rotate("J2000", "MOON_ME", et, [sun[0] - moon[0], sun[1] - moon[1], sun[2] - moon[2]])?;
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let lat = (d[2] / r).asin().to_degrees();
        let lon = d[1].atan2(d[0]).to_degrees().rem_euclid(360.);
        let b = ((lon / 0.25) as usize).min(nb - 1);
        lo[b] = lo[b].min(lat);
        hi[b] = hi[b].max(lat);
        n += 1;
        t += dt;
    }
    ensure!(lo.iter().all(|v| v.is_finite()), "some longitude bins are empty; reduce the step");
    let f = hdf5::File::create(&a[2])?;
    save_vec(&f, "bin_centre_lon_deg", &(0..nb).map(|i| (i as f64 + 0.5) * 0.25).collect::<Vec<_>>())?;
    save_vec(&f, "min_subsolar_lat_deg", &lo)?;
    save_vec(&f, "max_subsolar_lat_deg", &hi)?;
    save_vec(&f, "utc_start_end_step_s", &[t0, t1, dt])?;
    text(&f, "method", "Geometric Moon-to-Sun direction from DE440 (de440s.bsp) rotated into MOON_ME (moon_pa_de440_200625.bpc, moon_de440_250416.tf) with CSPICE; per 0.25-degree sub-solar longitude bin the extreme sub-solar latitudes over the sampled interval.")?;
    println!("{} samples; sub-solar latitude {:.3}..{:.3} deg", n, lo.iter().cloned().fold(f64::INFINITY, f64::min), hi.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
    Ok(())
}
