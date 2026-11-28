// MPI power-only incidence statistics. No phase/coherence estimation.
use anyhow::{ensure, Result};
use lunar_sar::*;
use mpi::{collective::SystemOperation, traits::*};
use std::path::Path;
fn main() -> Result<()> {
    let u = mpi::initialize().unwrap();
    let w = u.world();
    let a: Vec<_> = std::env::args().collect();
    if let Err(e) = run(Path::new(&a[1]), &w) {
        eprintln!("rank {}: {e:#}", w.rank());
        w.abort(1)
    }
    w.barrier();
    Ok(())
}
fn run(p: &Path, w: &mpi::topology::SimpleCommunicator) -> Result<()> {
    ensure!(w.size() == 128, "echo product has 128 MPI shards");
    let h = hdf5::File::open(p.join(format!(
        "focused-hour-ruisdap-pilot/echoes/rank-{:03}.h5",
        w.rank()
    )))?;
    let ts = read_vec(&h, "utc_s")?;
    let front = read_vec(&h, "gate_start_s")?;
    let data = h.dataset("complex_echo")?.read_raw::<f32>()?;
    let ns = h.dataset("complex_echo")?.shape()[1];
    let fs = read_vec(&h, "sample_rate_hz")?[0];
    let ipp = read_vec(&h, "ipp_s")?[0];
    let g = hdf5::File::open(p.join("geometry-rust.h5"))?;
    let gt = read_vec(&g, "utc_s")?;
    let gc = read_vec(&g, "center_delay_s")?;
    let gn = read_vec(&g, "near_delay_s")?;
    let start = chrono::DateTime::parse_from_rfc3339("2026-11-27T19:00:00Z")?.timestamp() as f64;
    let radius = 1737.4;
    let d0 = interp(&gt, &gc, start + 1800.) * LIGHT / 2.;
    let r0 = d0 - radius;
    let mut sums = vec![0.; 12 * 90 * 5];
    let mut noise = vec![0.; 24];
    for (i, &t) in ts.iter().enumerate() {
        let b = ((t - start) / 300.).floor() as usize;
        ensure!(b < 12, "time block");
        let d = interp(&gt, &gc, t) * LIGHT / 2.;
        let near = interp(&gt, &gn, t);
        let order = (near / ipp).floor();
        for j in 0..ns {
            let k = (i * ns + j) * 2;
            let power = (data[k] as f64).powi(2) + (data[k + 1] as f64).powi(2);
            let r = (front[i] + j as f64 / fs + order * ipp) * LIGHT / 2.;
            let depth = r - near * LIGHT / 2.;
            if depth > 1900. && depth < 2200. {
                noise[2 * b] += power;
                noise[2 * b + 1] += 1.;
            }
            let ct = (d * d - radius * radius - r * r) / (2. * radius * r);
            if !(0.0..=1.0).contains(&ct) {
                continue;
            }
            let angle = ct.acos().to_degrees();
            let bin = (angle.floor() as usize).min(89);
            let base = (b * 90 + bin) * 5;
            let corr = (r / r0).powi(3) * (d / d0);
            sums[base] += power;
            sums[base + 1] += power * corr;
            sums[base + 2] += corr;
            sums[base + 3] += 1.;
            sums[base + 4] += angle;
        }
    }
    let mut all = vec![0.; sums.len()];
    let mut nn = vec![0.; noise.len()];
    w.all_reduce_into(&sums[..], &mut all[..], SystemOperation::sum());
    w.all_reduce_into(&noise[..], &mut nn[..], SystemOperation::sum());
    if w.rank() == 0 {
        std::fs::create_dir_all(p.join("scattering"))?;
        let out = hdf5::File::create(p.join("scattering/incidence-statistics.h5"))?;
        out.new_dataset::<f64>()
            .shape((12, 90, 5))
            .create("power_sums")?
            .write_raw(&all)?;
        out.new_dataset::<f64>()
            .shape((12, 2))
            .create("noise_sums")?
            .write_raw(&nn)?;
        save_vec(
            &out,
            "incidence_edges_deg",
            &(0..=90).map(|i| i as f64).collect::<Vec<_>>(),
        )?;
        save_vec(&out, "utc_extent_s", &[start, start + 3600.])?;
        save_vec(&out, "reference_centre_range_km", &[d0])?;
        text(&out,"columns","sum raw power, sum range/annulus-corrected power, sum correction, sample count, sum incidence degrees")?;
        text(&out,"geometry","theta=acos((D^2-R^2-r^2)/(2 R r)); D=c*centre_two_way_delay/2; r=unaliased measured slant range; sphere R=1737.4 km. Ring area per delay sample dA=2*pi*R*r/D*dr; finite-range/area correction (r/r0)^3*(D/D0). No antenna-beam correction; no terrain correction. Bins include all observed azimuths.")?;
        text(&out, "implementation", include_str!("scattering-law.rs"))?;
        println!("Incidence power statistics: 12 five-minute blocks, 90 incidence bins, full 4 MHz decoded echoes");
    }
    Ok(())
}
