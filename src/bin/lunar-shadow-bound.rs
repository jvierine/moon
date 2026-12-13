//! Certify terrain occultation for a continuous band containing the modern solar disk.
use anyhow::{ensure, Result};
use lunar_sar::text;
use std::{env, fs};
const NX: usize = 23040;
const NY: usize = 11520;
const BINS: usize = 720;
#[derive(Copy, Clone)]
struct Sky {
    az: f64,
    alt: f64,
}
fn edge(a: Sky, b: Sky, h: &mut [f64; BINS]) {
    if a.alt.min(b.alt) <= 0. || !(a.az.is_finite() && b.az.is_finite()) {
        return;
    }
    let delta = (b.az - a.az + 180.).rem_euclid(360.) - 180.;
    if delta.abs() > 179.9 {
        return;
    }
    let x = a.az.min(a.az + delta) * 2.;
    let y = a.az.max(a.az + delta) * 2.;
    for i in x.ceil() as i32..y.floor() as i32 {
        let k = i.rem_euclid(BINS as i32) as usize;
        h[k] = h[k].max(a.alt.min(b.alt));
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = env::args().collect();
    ensure!(a.len() == 4, "lunar-shadow-bound LDEM64 WITNESS_H5 OUT_H5");
    let bytes = fs::read(&a[1])?;
    ensure!(bytes.len() == 2 * NX * NY);
    let dn: Vec<_> = bytes
        .chunks_exact(2)
        .map(|v| i16::from_le_bytes(v.try_into().unwrap()))
        .collect();
    drop(bytes);
    let r = |j: usize, i: isize| {
        1737.4 + 0.0005 * f64::from(dn[j * NX + i.rem_euclid(NX as isize) as usize])
    };
    let lat: Vec<_> = (0..NY)
        .map(|y| (90. - (y as f64 + 0.5) / 64.).to_radians().sin_cos())
        .collect();
    let f = hdf5::File::open(&a[2])?;
    let rows = f
        .dataset("longitude_latitude_sunlit_utc_s")?
        .read_raw::<f64>()?;
    let mut result = vec![];
    let mut count = [[0usize; 2]; 3];
    let min = 1737.4 + 0.0005 * f64::from(*dn.iter().min().unwrap());
    let max = 1737.4 + 0.0005 * f64::from(*dn.iter().max().unwrap());
    // Inscribed sphere lies below every chord of the fine DEM triangulation.
    let floor = -((min - 0.001) / max).acos().to_degrees();
    for row in rows.chunks_exact(3).filter(|r| r[2].is_nan()) {
        let (lon, la) = (row[0], row[1]);
        let i = (lon * 64.).floor() as isize;
        let j = ((90. - la) * 64.).floor() as usize;
        let r0 = r(j, i);
        let (s, c) = lat[j];
        let mut horizon = [floor; BINS];
        let hw = 24isize;
        let hx = (hw as f64 / c).ceil() as isize;
        let n = (2 * hx + 1) as usize;
        let mut prev = vec![Sky { az: 0., alt: -90. }; n];
        for v in -hw..=hw {
            let jj = (j as isize + v) as usize;
            let (s2, c2) = lat[jj];
            let mut line = prev.clone();
            for u in -hx..=hx {
                let idx = (u + hx) as usize;
                let (sl, cl) = (u as f64 / 64.).to_radians().sin_cos();
                let rr = r(jj, i + u);
                let east = rr * c2 * sl;
                let north = rr * (c * s2 - s * c2 * cl);
                let up = rr * (s * s2 + c * c2 * cl) - r0;
                let k = if u == 0 && v == 0 {
                    Sky {
                        az: f64::NAN,
                        alt: -90.,
                    }
                } else {
                    Sky {
                        az: east.atan2(north * la.signum()).to_degrees(),
                        alt: up.atan2(east.hypot(north)).to_degrees(),
                    }
                };
                if idx > 0 {
                    edge(line[idx - 1], k, &mut horizon)
                }
                if v > -hw {
                    edge(prev[idx], k, &mut horizon);
                    if idx + 1 < n {
                        edge(prev[idx + 1], k, &mut horizon)
                    }
                }
                line[idx] = k;
            }
            prev = line;
        }
        // For directions above the terrain lower bound, minimize the absolute-hemisphere
        // declination over the full azimuth sector and all elevations up to the zenith.
        // The minimum in elevation is at an endpoint, since the interior stationary
        // point (if present in this range) is a maximum for positive polar latitude.
        let mut lower: f64 = 90.;
        for (k, &h) in horizon.iter().enumerate() {
            let a = (k as f64 / 2.).to_radians();
            let b = ((k + 1) as f64 / 2.).to_radians();
            let u = a.cos().min(b.cos());
            let (sh, ch) = h.to_radians().sin_cos();
            let val = (s.abs() * sh + c * ch * u)
                .min(s.abs())
                .clamp(-1., 1.)
                .asin()
                .to_degrees();
            lower = lower.min(val);
        }
        let z = usize::from(la.abs() >= 45.) + usize::from(la.abs() >= 58.);
        // 1.7 degrees for the centre plus 0.30 for solar semidiameter, parallax and aberration.
        let blocked = lower > 2.001;
        count[z][usize::from(blocked)] += 1;
        result.extend([lon, la, lower, f64::from(blocked)]);
    }
    let f = hdf5::File::create_excl(&a[3])?;
    f.new_dataset::<f64>()
        .shape((result.len() / 4, 4))
        .create("lon_lat_min_visible_declination_deg_certified")?
        .write_raw(&result)?;
    text(&f,"method","Only cells with no previous solar witness. Guaranteed terrain horizons use complete half-degree azimuth intervals subtended by positive-elevation DEM edges. Entire apparent solar disk enclosed in +/-2 degrees declination, every longitude and every hour angle, present-day geometry. Uncertified is unknown; surface is the LDEM64 triangulation. Sub-grid pits and overhangs unresolved.")?;
    println!("Bands 0..45,45..58,58..65 degrees: [unresolved, fully terrain-blocked] {count:?}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn horizon_updates_only_complete_intervals_across_north() {
        let mut h = [-9.; BINS];
        edge(Sky { az: 359.7, alt: 4. }, Sky { az: 1.1, alt: 6. }, &mut h);
        assert_eq!((h[719], h[0], h[1], h[2]), (-9., 4., 4., -9.));
    }
}
