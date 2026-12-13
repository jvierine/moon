//! Forward sensitivity of each October 18 dwell using logged Sanya steering and bistatic path lengths.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, spice::*, text, LIGHT};
use std::{env, path::Path};
#[path = "fast_support/radiometry.rs"]
mod radiometry;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
struct State {
    tx: V,
    rx: V,
    local: [V; 3],
    pointing: [f64; 2],
    w: f64,
}
fn main() -> Result<()> {
    let a: Vec<_> = env::args().collect();
    ensure!(
        a.len() == 6,
        "fast-tx-field DATA_ROOT SYISR_30S KERNEL_DIR CSPICE_LIB OUT_H5"
    );
    let s = Spice::new(&a[4], Path::new(&a[3]), "de440s.bsp")?.with_receiver(geodetic(
        25.652951816,
        106.856666872,
        1.110029,
    ));
    let f = hdf5::File::open(&a[2])?;
    let g = f.group("20221018")?;
    let read = |k: &str| -> Result<Vec<f64>> { Ok(g.dataset(k)?.read_raw()?) };
    let t = read("utc_s")?;
    let el = read("el_deg")?;
    let az = read("az_deg")?;
    let n = read("pulses")?;
    let base = Path::new(&a[1]);
    let st = hdf5::File::open(base.join("root-20221018/sector-states.h5"))?;
    let epoch = read_vec(&st, "epoch_utc_s")?[0];
    let fc = read_vec(&st, "carrier_hz")?[0];
    let (la, lo) = (18.3492f64.to_radians(), 109.6222f64.to_radians());
    let axes = [
        [-lo.sin(), lo.cos(), 0.],
        [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
        [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
    ];
    let mut grid = Vec::new();
    for l in std::fs::read_to_string(base.join("centres/20221018-one/windows.txt"))?.lines() {
        let z: Vec<_> = l.split_whitespace().collect();
        let start = epoch + z[1].parse::<f64>()?;
        let end = epoch + z[2].parse::<f64>()?;
        let mut frames = Vec::new();
        for (i, &utc) in t.iter().enumerate() {
            if utc < start || utc > end || n[i] < 100. {
                continue;
            }
            let et = s.et(utc)?;
            let rx = s.rx_site(et)?;
            let mut b = et - 1.3;
            for _ in 0..4 {
                b = et - norm(sub(s.position("MOON", b)?, rx)) / LIGHT
            }
            let moon = s.position("MOON", b)?;
            let mut txet = b - 1.3;
            for _ in 0..4 {
                txet = b - norm(sub(s.site(txet)?, moon)) / LIGHT
            }
            let station = s.site(txet)?;
            let rot = |v| s.rotate("J2000", "MOON_ME", b, v);
            let w =
                (0.5 - 0.5 * (std::f64::consts::TAU * (utc - start) / (end - start)).cos()).powi(2);
            let mut local = [[0.; 3]; 3];
            for j in 0..3 {
                local[j] = rot(s.rotate("ITRF93", "J2000", txet, axes[j])?)?;
            }
            let e = el[i].to_radians();
            let a = az[i].to_radians();
            frames.push(State {
                tx: rot(sub(station, moon))?,
                rx: rot(sub(rx, moon))?,
                local,
                pointing: [e.cos() * a.sin(), e.cos() * a.cos()],
                w,
            });
        }
        ensure!(!frames.is_empty());
        let total: f64 = frames.iter().map(|a| a.w).sum();
        for j in 0..radiometry::SIZE {
            for i in 0..radiometry::SIZE {
                let x = -2600. + i as f64 * radiometry::STEP;
                let y = -2600. + j as f64 * radiometry::STEP;
                let p = mul(surface::pos(x, y), 1737.4);
                let mut sum = 0.;
                for v in &frames {
                    let beam = sub(p, v.tx);
                    let rt = norm(beam);
                    let rr = norm(sub(p, v.rx));
                    let dir = mul(beam, rt.recip());
                    let q = 440e6 / fc;
                    let u = (dot(dir, v.local[0]) - q * v.pointing[0]) / 1.07f64.to_radians();
                    let w = (dot(dir, v.local[1]) - q * v.pointing[1]) / 1.46f64.to_radians();
                    sum += v.w
                        * dot(dir, v.local[2]).max(0.).powf(1.37)
                        * (-4. * 2f64.ln() * (u * u + w * w)).exp()
                        * (385000. * 385000. / (rt * rr)).powi(2);
                }
                grid.push((-10. * (sum / total).log10()) as f32);
            }
        }
    }
    let h = hdf5::File::create_excl(&a[5])?;
    radiometry::Field { db: grid }.save(&h)?;
    text(&h,"transmit_model","Logged SYISR steering azimuth/elevation. One-way sin(elevation)^1.37, 440 MHz phase steering at actual carrier, 1.07 by 1.46 degree power FWHM, full-dwell squared Hann integration. Finite bistatic path loss at each surface location relative to 385000 km on both legs. No forward-power meter available.")?;
    Ok(())
}
