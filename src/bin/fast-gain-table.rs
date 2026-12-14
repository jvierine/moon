//! Relative directional gains for FAST patch centres on the DE440 lunar frame.
use anyhow::{ensure, Result};
use hdf5::types::FixedAscii;
use lunar_sar::{read_vec, save_vec, spice::*, text};
use std::{collections::HashSet, path::Path};

#[path = "fast_support/tx.rs"]
mod tx;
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
        let pattern = tx::Transmit::new(&spice, carrier_hz, &time)?;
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
            let gain = pattern.gain(point);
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
