//! Relative directional gains for FAST patch centres on the DE440 lunar frame.
use anyhow::{ensure, Result};
use hdf5::types::FixedAscii;
use lunar_sar::{read_vec, save_vec, spice::*, text, LIGHT};
use std::{collections::HashSet, path::Path};

const TX_LAT: f64 = 18.3492;
const TX_LON: f64 = 109.6222;

fn dot(a: V, b: V) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: V) -> V {
    mul(a, norm(a).recip())
}

fn main() -> Result<()> {
    let mut args: Vec<_> = std::env::args().collect();
    let tx_only = args.last().is_some_and(|arg| arg == "--tx-only");
    if tx_only {
        args.pop();
    }
    ensure!(
        args.len() >= 7,
        "usage: fast-gain-table CSPICE_LIB KERNEL_DIR OUTPUT PREFIX CARRIER_HZ CENTRES [CENTRES ...] [--tx-only]"
    );
    let spice = Spice::new(&args[1], Path::new(&args[2]), "de440s.bsp")?;
    let carrier_hz: f64 = args[5].parse()?;
    ensure!(carrier_hz.is_finite() && carrier_hz > 0.);
    let steering = 440e6 / carrier_hz;
    let (slat, clat) = TX_LAT.to_radians().sin_cos();
    let (slon, clon) = TX_LON.to_radians().sin_cos();
    let east = [-slon, clon, 0.];
    let north = [-slat * clon, -slat * slon, clat];
    let up = [clat * clon, clat * slon, slat];
    let width_e = 1.07_f64.to_radians();
    let width_n = 1.46_f64.to_radians();
    let mut keys = Vec::new();
    let mut seen = HashSet::new();
    let (mut tx_db, mut rx_db, mut mult_db) = (Vec::new(), Vec::new(), Vec::new());
    for path in &args[6..] {
        let input = hdf5::File::open(path)?;
        let ids = read_vec(&input, "index")?;
        let lons = read_vec(&input, "lon_deg")?;
        let lats = read_vec(&input, "lat_deg")?;
        let rx = read_vec(&input, "beam_gain_db")?;
        let time = read_vec(&input, "utc_start_end_s")?;
        ensure!(time.len() == 2 && time[0].is_finite() && time[1] > time[0]);
        ensure!([lons.len(), lats.len(), rx.len()]
            .iter()
            .all(|n| *n == ids.len()));
        let steps = ((time[1] - time[0]) / 60.).ceil() as usize;
        let mut frames = Vec::with_capacity(steps);
        for i in 0..steps {
            let et = spice.et(time[0] + (i as f64 + 0.5) * (time[1] - time[0]) / steps as f64)?;
            let tx = spice.site(et)?;
            let mut bounce = et + 1.3;
            for _ in 0..4 {
                bounce = et + norm(sub(spice.position("MOON", bounce)?, tx)) / LIGHT;
            }
            let origin = spice.rotate(
                "J2000",
                "ITRF93",
                et,
                sub(spice.position("MOON", bounce)?, tx),
            )?;
            let mut axes = [[0.; 3]; 3];
            for i in 0..3 {
                let mut basis = [0.; 3];
                basis[i] = 1.;
                axes[i] = spice.rotate(
                    "J2000",
                    "ITRF93",
                    et,
                    spice.rotate("MOON_ME", "J2000", bounce, basis)?,
                )?;
            }
            frames.push((origin, axes));
        }
        for ((id, lon), (lat, rx)) in ids.into_iter().zip(lons).zip(lats.into_iter().zip(rx)) {
            ensure!(
                id >= 0.
                    && id.fract() == 0.
                    && lon.is_finite()
                    && lat.abs() <= 90.
                    && rx.is_finite()
            );
            let key = format!("{}-{:05}", args[4], id as u64);
            ensure!(seen.insert(key.clone()), "duplicate patch {key}");
            keys.push(FixedAscii::<16>::from_ascii(&key)?);
            let (slo, clo) = lon.to_radians().sin_cos();
            let (sla, cla) = lat.to_radians().sin_cos();
            let point = mul([cla * clo, cla * slo, sla], 1737.4);
            let gain: f64 = frames
                .iter()
                .map(|(origin, axes)| {
                    let offset = add(
                        add(mul(axes[0], point[0]), mul(axes[1], point[1])),
                        mul(axes[2], point[2]),
                    );
                    let target = unit(add(*origin, offset));
                    let bore = unit(*origin);
                    let du = (dot(target, east) - steering * dot(bore, east)) / width_e;
                    let dv = (dot(target, north) - steering * dot(bore, north)) / width_n;
                    dot(target, up).max(0.).powf(1.37)
                        * (-4. * 2_f64.ln() * (du * du + dv * dv)).exp()
                })
                .sum::<f64>()
                / steps as f64;
            ensure!(
                gain.is_finite() && gain > 0.,
                "zero transmit gain for {key}"
            );
            let tx = 10. * gain.log10();
            tx_db.push(tx);
            rx_db.push(rx);
            mult_db.push(if tx_only { -tx } else { -tx - rx });
        }
    }
    let output = hdf5::File::create_excl(&args[3])?;
    output
        .new_dataset_builder()
        .with_data(&keys)
        .create("key")?;
    save_vec(&output, "tx_gain_db", &tx_db)?;
    save_vec(&output, "rx_gain_db", &rx_db)?;
    save_vec(&output, "multiplier_db", &mult_db)?;
    let mode = if tx_only {
        "Transmit correction only. Nominal FAST gains recorded for comparison."
    } else {
        "Transmit and nominal FAST receive corrections."
    };
    let model = format!("Relative only. {mode} Sanya sin(el)^1.37 times Gaussian direction-cosine beam, 1.07 by 1.46 deg widths and 440 MHz steering table assumed. Transmit gain averaged in linear power. The empirical scattering law is applied separately in focusing.");
    text(&output, "model", &model)?;
    println!("{} patches. {mode}", keys.len());
    Ok(())
}
