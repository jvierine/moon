//! Three-hundred-kHz configuration of the shared native-bandwidth terrain patch focuser.
use anyhow::Result;
use mpi::traits::*;
use std::path::Path;
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let root = Path::new(&a[1]);
    let mut cfg = lunar_sar::patch_focus::Config::lfm300(w.size() as usize);
    cfg.output = Some(root.join("tycho-native-law-1km"));
    if let Err(e) = lunar_sar::patch_focus::run(root, &w, usize::MAX, &cfg) {
        eprintln!("{e:#}");
        w.abort(1);
    }
    w.barrier();
    Ok(())
}
