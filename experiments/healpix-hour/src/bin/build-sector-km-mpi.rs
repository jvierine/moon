#[path = "../sector_layout.rs"]
mod sector_layout;
// Coarse geometric power pilot. Time histogram approximates the coherent PSF.
// Use only to assess coverage and test the joint matrix plumbing.
use anyhow::{Context, Result};
use lunar_sar::frame::Frame;
use lunar_sar::{spice::*, *};
use mpi::traits::*;
use std::{collections::BTreeMap, path::Path};
const R: f64 = 1737.4;
const FC: f64 = 440e6;
const NQ: usize = 257;
const NR: usize = 1783;
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(v: V) -> V {
    mul(v, 1. / norm(v))
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let root = Path::new(&args[1]);
    let mpi = mpi::initialize().context("initialize MPI")?;
    let world = mpi.world();
    let rank = world.rank() as usize;
    let size = world.size() as usize;
    let centers_q = sector_layout::centers()?;
    let (edge, core) = sector_layout::observation_bounds()?;
    let assigned = (rank..48 * centers_q.len()).step_by(size).count();
    let run_started = std::time::Instant::now();
    let mut completed = 0;
    eprintln!("rank {rank}/{size} initialized, assigned {assigned} focus maps");

    let mut offsets = vec![0u64];
    let mut columns = Vec::new();
    let mut values = Vec::new();
    let mut observed = Vec::new();
    let mut weights = Vec::new();
    let mut groups = Vec::new();
    let order = std::env::var("LUNAR_HEALPIX_ORDER")
        .map(|s| s.parse::<u8>())
        .unwrap_or(Ok(11))?;
    anyhow::ensure!((5..=11).contains(&order));
    let centers = root.join(format!("order{order}.bin"));
    let count = 12usize << (2 * order);
    anyhow::ensure!(std::fs::metadata(&centers)?.len() == (count * 24) as u64);
    for (sector, &q0) in centers_q.iter().enumerate() {
        for window in 0..24 {
            for (branch, name) in ["north", "south"].iter().enumerate() {
                if ((sector * 24 + window) * 2 + branch) % size != rank {
                    continue;
                }
                let started = std::time::Instant::now();
                let label = format!(
                    "rank {rank} sector {} window {} {name}",
                    sector + 1,
                    window + 1
                );
                eprintln!("{label}: starting block {}/{assigned}", completed + 1);
                let mut last_report = started;
                let h = hdf5::File::open(
                    root.join(format!("sector-{sector}/frame-{window:03}-{name}.h5")),
                )?;
                let tag = read_vec(&h, "focus_fraction_and_hemisphere")?;
                anyhow::ensure!(
                    tag.len() == 2 && (tag[0] - q0).abs() < 1e-10 && tag[1] == branch as f64,
                    "sector geometry mismatch"
                );
                let midpoint = Frame {
                    data: read_vec(&h, "focus_midpoint_state")?.try_into().unwrap(),
                };
                let states: Vec<_> = read_vec(&h, "focus_state_samples")?
                    .chunks_exact(36)
                    .map(|v| Frame {
                        data: v.try_into().unwrap(),
                    })
                    .collect();
                let view = midpoint.view();
                let d = norm(view);
                let u = unit(view);
                let rate: V = read_vec(&h, "focus_view_rate")?.try_into().unwrap();
                let e = unit(rate);
                let mut n = unit([
                    u[1] * e[2] - u[2] * e[1],
                    u[2] * e[0] - u[0] * e[2],
                    u[0] * e[1] - u[1] * e[0],
                ]);
                if (n[2] > 0.) != (branch == 0) {
                    n = mul(n, -1.);
                }
                let mut rows = vec![BTreeMap::<u64, f64>::new(); NR * NQ];
                let data = read_vec(&h, "signed_power_density_over_reference_noise")?;
                let reference_delay = read_vec(&h, "focus_delay_reference")?;
                let stored_ranges = read_vec(&h, "raster_range_centers_km")?;
                let stored_track = read_vec(&h, "raster_focus_track_hz")?;
                let stored_span = read_vec(&h, "raster_half_span_hz")?;
                anyhow::ensure!(
                    reference_delay.len() == 2
                        && [stored_ranges.len(), stored_track.len(), stored_span.len()] == [NR; 3]
                );
                anyhow::ensure!(
                    stored_ranges
                        .iter()
                        .enumerate()
                        .all(|(i, v)| (*v - i as f64).abs() < 1e-8),
                    "range raster mismatch"
                );
                let axis = add(mul(e, q0), mul(n, (1. - q0 * q0).sqrt()));
                let focus_point = |slant: f64| {
                    let mu = (((d - slant) * (d + slant) + R * R) / (2. * d * R)).clamp(-1., 1.);
                    mul(add(mul(u, mu), mul(axis, (1. - mu * mu).sqrt())), R)
                };
                let mut max_track_error = 0f64;
                for k in [50usize, 250, 600, 1000, 1400, 1650] {
                    let point = focus_point(d - R + stored_ranges[k]);
                    let coeff = lunar_sar::cheby::fit(
                        &states.iter().map(|f| f.delay(point)).collect::<Vec<_>>(),
                    );
                    let slope = (lunar_sar::cheby::eval(&coeff, 1. / 300.)
                        - lunar_sar::cheby::eval(&coeff, -1. / 300.))
                        / 2.;
                    max_track_error = max_track_error
                        .max((stored_track[k] + FC * (slope - reference_delay[1])).abs());
                }
                eprintln!(
                    "{label}: maximum saved focus-track check error {:.6} Hz",
                    max_track_error
                );
                anyhow::ensure!(
                    max_track_error < 0.005,
                    "saved focus track differs by more than one Doppler bin"
                );
                use std::io::Read;

                let mut centers =
                    std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(&centers)?);
                let mut bytes = [0u8; 24];
                for j in 0..count {
                    if j > 0
                        && (j == 10_000
                            || (j % 16384 == 0 && last_report.elapsed().as_secs() >= 60))
                    {
                        let elapsed = started.elapsed().as_secs_f64();
                        let rate = j as f64 / elapsed;
                        let block_eta = (count - j) as f64 / rate;
                        let rank_eta =
                            block_eta + (assigned - completed - 1) as f64 * count as f64 / rate;
                        eprintln!("{label}: scanned {j}/{count} ({:.2}%), {rate:.0} cells/s, elapsed {elapsed:.1}s, estimated block remaining {:.1}m, rank remaining {:.1}m",
        100. * j as f64 / count as f64, block_eta / 60., rank_eta / 60.);
                        last_report = std::time::Instant::now();
                    }
                    centers.read_exact(&mut bytes)?;

                    let p = [0, 1, 2]
                        .map(|a| f64::from_le_bytes(bytes[a * 8..a * 8 + 8].try_into().unwrap()));

                    let mu = dot(p, u);
                    if mu <= R / d {
                        continue;
                    }
                    let rho = (1. - mu * mu).sqrt();
                    let r = norm(sub(view, mul(p, R)));

                    let span = 2. * FC / LIGHT * d * R / r * norm(rate) * rho;
                    if span < 0.005 {
                        continue;
                    }
                    let target = mul(p, R);
                    let target_mid = midpoint.delay(target);
                    let mapped_range = (target_mid - reference_delay[0]) * LIGHT / 2.;
                    let reference = focus_point(d - R + mapped_range);
                    let differential = lunar_sar::cheby::fit(
                        &states
                            .iter()
                            .map(|f| f.delay(target) - f.delay(reference))
                            .collect::<Vec<_>>(),
                    );
                    let drift = |x: f64| {
                        -FC * (lunar_sar::cheby::eval(&differential, x + 0.0001)
                            - lunar_sar::cheby::eval(&differential, x - 0.0001))
                            / 0.06
                    };

                    for t in -8..=8 {
                        let x = t as f64 / 9.;
                        let weight = (0.5 + 0.5 * (std::f64::consts::PI * x).cos()).powi(2) / 6.75;

                        let r_out = mapped_range
                            + (lunar_sar::cheby::eval(&differential, x)
                                - lunar_sar::cheby::eval(&differential, 0.))
                                * LIGHT
                                / 2.;
                        let a = (r_out + 0.5).floor() as isize;
                        if !(0..NR as isize).contains(&a) || stored_span[a as usize] <= 0. {
                            continue;
                        }
                        let q_out = q0 + drift(x) / stored_span[a as usize];
                        let b = ((q_out - q0 + 0.13) * NQ as f64 / 0.26).floor() as isize;
                        if (0..NR as isize).contains(&a) && (0..NQ as isize).contains(&b) {
                            *rows[a as usize * NQ + b as usize]
                                .entry(j as u64)
                                .or_default() += weight;
                        }
                    }
                }
                eprintln!(
                    "{label}: cell scan complete in {:.1}s, assembling sparse rows",
                    started.elapsed().as_secs_f64()
                );
                let first_row = observed.len();
                for (i, row) in rows.into_iter().enumerate() {
                    let a = i / NQ;
                    let b = i % NQ;
                    let half_bin = 0.13 / NQ as f64;
                    let q = q0 - 0.13 + (2 * b + 1) as f64 * half_bin;
                    if !sector_layout::accept_bin(q, half_bin, q0, edge, core) {
                        continue;
                    }
                    let mut sum = 0.;
                    let mut count = 0;
                    for y in a..a + 1 {
                        for x in b * 257 / NQ..(b + 1) * 257 / NQ {
                            let value = data[y * 257 + x];
                            if value.is_finite() {
                                sum += value;
                                count += 1;
                            }
                        }
                    }
                    if row.is_empty() || count == 0 {
                        continue;
                    }
                    let total: f64 = row.values().sum();
                    for (j, v) in row {
                        columns.push(j);
                        values.push(v / total);
                    }
                    offsets.push(columns.len() as u64);
                    observed.push(sum / count as f64);
                    groups.push(window as u8);
                    weights.push(count as f64);
                }
                completed += 1;
                eprintln!("{label}: finished block {completed}/{assigned}, {} rows, {:.1}s since rank start",
    observed.len() - first_row, run_started.elapsed().as_secs_f64());
            }
        }
    }
    let ids: Vec<_> = columns
        .iter()
        .copied()
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    for col in &mut columns {
        *col = ids.binary_search(col).unwrap() as u64;
    }
    eprintln!(
        "rank {rank}: writing {} rows and {} nonzeros",
        observed.len(),
        values.len()
    );
    let out = hdf5::File::create_excl(root.join(format!("response-{rank:03}.h5")))?;
    out.new_dataset_builder()
        .with_data(&offsets)
        .create("row_offsets")?;
    out.new_dataset_builder()
        .with_data(&columns)
        .create("column_indices")?;
    out.new_dataset_builder()
        .with_data(&ids)
        .create("nested_index")?;
    out.new_dataset_builder()
        .with_data(&vec![order; ids.len()])
        .create("healpix_order")?;
    out.new_dataset_builder()
        .with_data(&groups)
        .create("measurement_group")?;
    out.new_dataset_builder()
        .with_data(&[rank as u64, size as u64])
        .create("mpi_layout")?;
    save_vec(&out, "power_response", &values)?;
    save_vec(&out, "observed_power", &observed)?;
    save_vec(&out, "inverse_variance", &weights)?;
    save_vec(&out, "expected_noise_power", &vec![0.; observed.len()])?;
    save_vec(&out, "doppler_observation_bounds", &[edge, core])?;
    save_vec(&out, "sector_centers", &centers_q)?;
    text(&out,"model","Spherical strip inversion pilot with observation edges excluded. Hann-squared time histogram of residual range and Doppler approximates smear. Row-normalized geometric area quadrature. Relative row weights from raster support counts. No coherent range response or covariance calibration.")?;
    println!(
        "{} measurements, {} HEALPix cells, {} coefficients",
        observed.len(),
        ids.len(),
        values.len()
    );
    Ok(())
}
