use anyhow::Result;
use mpi::traits::*;
use std::path::Path;
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    let cfg = lunar_sar::patch_focus::Config::lfm300(w.size() as usize);
    if let Err(e) = lunar_sar::empirical_native::fit_native(Path::new(&a[1]), &w, &cfg) {
        eprintln!("{e:#}");
        w.abort(1);
    }
    w.barrier();
    Ok(())
}
