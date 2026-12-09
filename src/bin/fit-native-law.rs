//! Per-experiment empirical scattering law from the decoded echo shards of a product root.
//!
//! mpirun -np N fit-native-law ROOT [--window START END] [--time-offset S] [--delay-bias S]
//!     [--pulse-mask MASK_H5] [--out NAME] [--fine-centre STEP_DEG UPTO_DEG] [--min-depth-km D]
//!     [--light-smoothing]
//!
//! START and END are seconds after the experiment epoch (sector-states.h5). Each rank reads
//! a round-robin share of the shards in 64-pulse chunks. Output: ROOT/NAME (default
//! scattering-law-native.h5) with the measured law and its smooth fit (model_relative_scattering).
use anyhow::{bail, Result};
use lunar_sar::{empirical_native::*, patch_focus::Config, read_pulse_mask, Experiment};
use mpi::traits::*;
use std::path::Path;
fn run(w: &mpi::topology::SimpleCommunicator) -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let root = Path::new(&a[1]);
    let e = Experiment::open(root)?;
    let mut opt = NativeLawOptions::default();
    let mut i = 2;
    while i < a.len() {
        let v = |k: usize| a.get(i + k).ok_or_else(|| anyhow::anyhow!("missing value for {}", a[i]));
        match a[i].as_str() {
            "--window" => {
                opt.window = Some((e.epoch + v(1)?.parse::<f64>()?, e.epoch + v(2)?.parse::<f64>()?));
                i += 1;
            }
            "--time-offset" => opt.time_offset = v(1)?.parse()?,
            "--delay-bias" => opt.delay_bias = v(1)?.parse()?,
            "--pulse-mask" => opt.mask = read_pulse_mask(Path::new(v(1)?))?,
            "--out" => opt.output = Some(v(1)?.clone()),
            "--fine-centre" => {
                opt.fine_deg = v(1)?.parse()?;
                opt.fine_upto_deg = v(2)?.parse()?;
                i += 1;
            }
            "--min-depth-km" => opt.min_depth_km = Some(v(1)?.parse()?),
            "--light-smoothing" => {
                opt.light_smoothing = true;
                i -= 1;
            }
            x => bail!("unknown option {x}"),
        }
        i += 2;
    }
    let mut cfg = Config::sixteen_mhz();
    cfg.epoch = e.epoch;
    cfg.fc = e.carrier_hz;
    cfg.fs = e.sample_rate_hz;
    cfg.ipp = e.ipp_s;
    cfg.blocks = e.blocks();
    cfg.shards = e.echo_shards;
    cfg.echo_dir = e.echo_dir.clone();
    fit_native_with(root, w, &cfg, &opt)
}
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    if let Err(e) = run(&w) {
        eprintln!("{e:#}");
        w.abort(1);
    }
    w.barrier();
    Ok(())
}
