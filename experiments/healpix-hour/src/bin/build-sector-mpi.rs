//! Coarse geometric power pilot. Time histogram approximates the coherent PSF.
//! Use only to assess coverage and test the joint matrix plumbing.
use anyhow::{Context, Result};
use lunar_sar::frame::Frame;
use lunar_sar::{spice::*, *};
use mpi::traits::*;
use std::{collections::BTreeMap, path::Path};
const R: f64 = 1737.4;
const FC: f64 = 440e6;
const NQ: usize = 26;
const NR: usize = 357;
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
    let mut offsets = vec![0u64];
    let mut columns = Vec::new();
    let mut values = Vec::new();
    let mut observed = Vec::new();
    let mut weights = Vec::new();
    let mut groups = Vec::new();
    let order = 5u8;
    let bytes = std::fs::read(root.join("order7.bin"))?;
    anyhow::ensure!(bytes.len() == 12 * 128 * 128 * 24);
    let points: Vec<V> = bytes
        .chunks_exact(24)
        .map(|row| [0, 1, 2].map(|j| f64::from_le_bytes(row[j * 8..j * 8 + 8].try_into().unwrap())))
        .collect();
    for sector in 0..9 {
        let q0 = -0.9 + 0.225 * sector as f64;
        for window in 0..24 {
            for (branch, name) in ["north", "south"].iter().enumerate() {
                if ((sector * 24 + window) * 2 + branch) % size != rank {
                    continue;
                }
                let h = hdf5::File::open(
                    root.join(format!("sector-{sector}/frame-{window:03}-{name}.h5")),
                )?;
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
                for (j, &p) in points.iter().enumerate() {
                    let mu = dot(p, u);
                    if mu <= R / d {
                        continue;
                    }
                    let rho = (1. - mu * mu).sqrt();
                    let r = norm(sub(view, mul(p, R)));
                    let range = r - (d - R);
                    let span = 2. * FC / LIGHT * d * R / r * norm(rate) * rho;
                    if span < 0.005 {
                        continue;
                    }
                    let q = dot(p, e) / rho;
                    // Estimate the drift discarded by this branch's nonlinear deramp.
                    let reference = mul(
                        add(
                            mul(u, mu),
                            mul(add(mul(e, q0), mul(n, (1. - q0 * q0).sqrt())), rho),
                        ),
                        R,
                    );
                    let target = mul(p, R);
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
                    let central = drift(0.);
                    for t in -8..=8 {
                        let x = t as f64 / 9.;
                        let weight = (0.5 + 0.5 * (std::f64::consts::PI * x).cos()).powi(2) / 6.75;
                        let q_out = q + (drift(x) - central) / span;
                        let r_out = range
                            + (lunar_sar::cheby::eval(&differential, x)
                                - lunar_sar::cheby::eval(&differential, 0.))
                                * LIGHT
                                / 2.;
                        let a = (r_out / 5.).floor() as isize;
                        let b = ((q_out - q0 + 0.13) * 100.).floor() as isize;
                        if (0..NR as isize).contains(&a) && (0..NQ as isize).contains(&b) {
                            *rows[a as usize * NQ + b as usize]
                                .entry(j as u64 >> (2 * (7 - order)))
                                .or_default() += weight;
                        }
                    }
                }
                for (i, row) in rows.into_iter().enumerate() {
                    let a = i / NQ;
                    let b = i % NQ;
                    let mut sum = 0.;
                    let mut count = 0;
                    for y in a * 5..((a + 1) * 5).min(1783) {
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
    text(&out,"model","All nine sectors, spherical order-5 pilot. Hann-squared time histogram of residual range and Doppler approximates smear. Row-normalized geometric area quadrature. Relative row weights from raster support counts. No coherent range response or covariance calibration.")?;
    println!(
        "{} measurements, {} HEALPix cells, {} coefficients",
        observed.len(),
        ids.len(),
        values.len()
    );
    Ok(())
}
