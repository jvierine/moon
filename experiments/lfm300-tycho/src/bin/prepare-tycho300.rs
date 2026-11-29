use anyhow::Result;
use mpi::traits::*;
use std::path::Path;
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let cfg = lunar_sar::patch_focus::Config::lfm300(w.size() as usize);
    let root = Path::new(&a[1]);
    if a.iter().any(|v| v == "--geometry-only") {
        return lunar_sar::patch_decode::geometry(root, &cfg);
    }
    if let Err(e) = lunar_sar::patch_decode::decode(root, &w, &cfg) {
        eprintln!("{e:#}");
        w.abort(1);
    }
    w.barrier();
    Ok(())
}
