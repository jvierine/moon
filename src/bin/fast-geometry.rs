//! Product-root geometry for the SYISR->FAST bistatic lunar link (sector-states.h5).
//!
//! fast-geometry KERNEL_DIR ROOT EPOCH_UTC BLOCKS CARRIER_HZ SHARDS [CSPICE_LIB]
//!
//! Writes the same layout the patch focuser reads for Sanya: per 600 s block, 13 Chebyshev-node
//! frames of locally linear barycentric states (receiver = FAST reflector-sphere centre, surveyed
//! ITRF position; transmitter = Sanya), mid-block frames, and the experiment layout (epoch, span,
//! carrier, 375 kHz sampling, 60 ms IPP, number of echo shards). A holdout check compares the
//! Chebyshev delay of three surface points against direct CSPICE light-time solutions.
use anyhow::{ensure, Result};
use lunar_sar::{
    cheby::{eval, fit},
    save_vec,
    spice::*,
};
use std::path::Path;
#[path = "patch_support/frame.rs"]
mod frame;
use frame::Frame;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 7, "usage: fast-geometry KERNEL_DIR ROOT EPOCH_UTC BLOCKS CARRIER_HZ SHARDS [CSPICE_LIB]");
    let lib = a.get(7).cloned().unwrap_or("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib".into());
    let s = Spice::new(&lib, Path::new(&a[1]), "de442s.bsp")?.with_receiver(geodetic(25.652951816, 106.856666872, 1.110029));
    let root = Path::new(&a[2]);
    let (epoch, blocks, fc, shards): (f64, usize, f64, usize) = (a[3].parse()?, a[4].parse()?, a[5].parse()?, a[6].parse()?);
    let (fs, ipp) = (375e3, 0.06);
    std::fs::create_dir_all(root)?;
    let mut frames = vec![];
    let mut mids = vec![];
    for b in 0..blocks {
        let mid = epoch + (b as f64 + 0.5) * 600.;
        for k in 0..13 {
            let utc = mid + 300. * (std::f64::consts::PI * (k as f64 + 0.5) / 13.).cos();
            frames.extend(Frame::prepare(&s, s.et(utc)?)?.data);
        }
        mids.extend(Frame::prepare(&s, s.et(mid)?)?.data);
    }
    let mut max_phase = 0f64;
    for b in 0..blocks {
        for (lon, lat, height) in [(0f64, -6.6f64, 0.), (30., 20., -3.), (2.2, -78.5, 4.)] {
            let (lo, la) = (lon.to_radians(), lat.to_radians());
            let p = mul([la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()], 1737.4 + height);
            let cf = fit(&frames[b * 13 * 36..(b + 1) * 13 * 36].chunks_exact(36).map(|v| Frame { data: v.try_into().unwrap() }.delay_with_ipp(p, ipp)).collect::<Vec<_>>());
            for x in [-0.83, -0.37, 0.13, 0.69, 0.94] {
                let et = s.et(epoch + (b as f64 + 0.5) * 600. + 300. * x)?;
                let mut tau = 2.6f64;
                for _ in 0..5 {
                    tau = s.surface(et + tau.rem_euclid(ipp), p)?;
                }
                max_phase = max_phase.max((eval(&cf, x) - tau).abs() * std::f64::consts::TAU * fc);
            }
        }
    }
    println!("{blocks} blocks from {epoch:.3}; holdout max phase {max_phase:.4} rad");
    ensure!(max_phase < 0.1, "geometry holdout phase {max_phase}");
    let h = hdf5::File::create(root.join("sector-states.h5"))?;
    save_vec(&h, "frames", &frames)?;
    save_vec(&h, "mid_frames", &mids)?;
    save_vec(&h, "holdout_max_phase_rad", &[max_phase])?;
    save_vec(&h, "epoch_utc_s", &[epoch])?;
    save_vec(&h, "span_s", &[blocks as f64 * 600.])?;
    save_vec(&h, "carrier_hz", &[fc])?;
    save_vec(&h, "sample_rate_hz", &[fs])?;
    save_vec(&h, "ipp_s", &[ipp])?;
    save_vec(&h, "echo_shards", &[shards as f64])?;
    save_vec(&h, "receiver_lat_lon_h_km", &[25.652951816, 106.856666872, 1.110029])?;
    save_vec(&h, "transmitter_lat_lon_h_km", &[18.3492, 109.6222, 0.060])?;
    Ok(())
}
