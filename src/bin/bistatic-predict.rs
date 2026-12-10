//! Predicted two-way delay and Doppler of a bistatic lunar link (transmitter at Sanya, receiver at
//! a given geodetic site) from CSPICE ephemerides.
//!
//! bistatic-predict KERNEL_DIR OUT.h5 START_UTC_S END_UTC_S STEP_S RX_LAT RX_LON RX_H_KM FC_HZ [CSPICE_LIB]
//!
//! For each receive time t: Moon-centre and leading-edge two-way delays (downlink light time from
//! the Moon to the receiver at t, uplink from the transmitter at the bounce time), and the
//! Moon-centre Doppler -fc d(delay)/dt (central difference over +-0.5 s), in the convention where
//! a received phasor exp(-i 2 pi fc delay(t)) has frequency -fc d(delay)/dt.
use anyhow::{ensure, Result};
use lunar_sar::{save_vec, spice::*};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 10, "usage: bistatic-predict KERNEL_DIR OUT.h5 START END STEP RX_LAT RX_LON RX_H_KM FC_HZ [CSPICE_LIB]");
    let f = |i: usize| a[i].parse::<f64>().unwrap();
    let (t0, t1, dt, fc) = (f(3), f(4), f(5), f(9));
    let lib = a.get(10).map(String::as_str).unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib");
    let s = Spice::new(lib, Path::new(&a[1]), "de442s.bsp")?.with_receiver(geodetic(f(6), f(7), f(8)));
    let n = ((t1 - t0) / dt).floor() as usize + 1;
    let (mut t, mut dc, mut dl, mut fd, mut rate) = (vec![], vec![], vec![], vec![], vec![]);
    for i in 0..n {
        let u = t0 + i as f64 * dt;
        let et = s.et(u)?;
        let c = s.echo(et, 0)?;
        let cm = s.echo(et - 0.5, 0)?;
        let cp = s.echo(et + 0.5, 0)?;
        let cmm = s.echo(et - 5.0, 0)?;
        let cpp = s.echo(et + 5.0, 0)?;
        t.push(u);
        dc.push(c);
        dl.push(s.echo(et, 1)?);
        fd.push(-fc * (cp - cm));
        // Doppler rate from a 10-s second difference.
        rate.push(-fc * (cpp - 2. * c + cmm) / 25.);
    }
    let h = hdf5::File::create(&a[2])?;
    save_vec(&h, "utc_s", &t)?;
    save_vec(&h, "centre_delay_s", &dc)?;
    save_vec(&h, "leading_edge_delay_s", &dl)?;
    save_vec(&h, "centre_doppler_hz", &fd)?;
    save_vec(&h, "centre_doppler_rate_hz_per_s", &rate)?;
    save_vec(&h, "receiver_lat_lon_h_km", &[f(6), f(7), f(8)])?;
    save_vec(&h, "carrier_hz", &[fc])?;
    eprintln!("{n} epochs; centre delay {:.6}..{:.6} s; Doppler {:.1}..{:.1} Hz; rate {:.4}..{:.4} Hz/s", dc[0], dc[n - 1], fd[0], fd[n - 1], rate[0], rate[n - 1]);
    Ok(())
}
