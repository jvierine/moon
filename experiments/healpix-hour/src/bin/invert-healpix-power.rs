//! Fit nonnegative surface power to a weighted, sparse joint response matrix.
//! Each column represents an adaptive NESTED HEALPix cell in Moon_ME.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};
use std::path::Path;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    ensure!(
        args.len() == 3,
        "usage: invert-healpix-power RESPONSE.h5 OUTPUT.h5"
    );
    let input = hdf5::File::open(Path::new(&args[1]))?;
    let offsets = input.dataset("row_offsets")?.read_raw::<usize>()?;
    let columns = input.dataset("column_indices")?.read_raw::<usize>()?;
    let response = read_vec(&input, "power_response")?;
    let observed = read_vec(&input, "observed_power")?;
    let noise = read_vec(&input, "expected_noise_power")?;
    let weights = read_vec(&input, "inverse_variance")?;
    let order = input.dataset("healpix_order")?.read_raw::<u8>()?;
    let index = input.dataset("nested_index")?.read_raw::<u64>()?;
    let n = index.len();
    let m = observed.len();
    ensure!(n > 0 && m > 0 && order.len() == n && noise.len() == m && weights.len() == m);
    ensure!(offsets.len() == m + 1 && offsets[0] == 0 && offsets[m] == response.len());
    ensure!(offsets.windows(2).all(|w| w[0] <= w[1]) && columns.len() == response.len());
    ensure!(columns.iter().all(|&j| j < n));
    ensure!(response
        .iter()
        .chain(&weights)
        .chain(&noise)
        .all(|&v| v.is_finite() && v >= 0.));
    ensure!(observed.iter().all(|v| v.is_finite()));
    let mut cells = std::collections::HashSet::new();
    for (&o, &j) in order.iter().zip(&index) {
        ensure!(o <= 29 && j < (12u64 << (2 * o)) && cells.insert((o, j)));
    }
    for (&o, &j) in order.iter().zip(&index) {
        ensure!(
            (0..o).all(|p| !cells.contains(&(p, j >> (2 * (o - p))))),
            "overlapping HEALPix cells"
        );
    }
    let mut transpose = vec![Vec::new(); n];
    let mut information = vec![0.; n];
    for i in 0..m {
        let mut coefficients = std::collections::BTreeMap::new();
        for k in offsets[i]..offsets[i + 1] {
            *coefficients.entry(columns[k]).or_insert(0.) += response[k];
        }
        for (j, value) in coefficients {
            transpose[j].push((i, value));
            information[j] += weights[i] * value * value;
        }
    }
    ensure!(
        information.iter().all(|&v| v.is_finite() && v > 0.),
        "unsupported HEALPix column"
    );
    let mut estimate = vec![0.; n];
    let mut prediction = noise;
    let mut iterations = 0;
    for iteration in 1..=20_000 {
        let mut change = 0f64;
        for j in 0..n {
            let gradient: f64 = transpose[j]
                .iter()
                .map(|&(i, a)| a * weights[i] * (prediction[i] - observed[i]))
                .sum();
            let new = (estimate[j] - gradient / information[j]).max(0.);
            let delta = new - estimate[j];
            if delta != 0. {
                for &(i, a) in &transpose[j] {
                    prediction[i] += delta * a;
                }
            }
            estimate[j] = new;
            change = change.max(delta.abs());
        }
        let scale = estimate.iter().copied().fold(0., f64::max);
        if change <= 1e-8 * scale.max(1e-12) {
            iterations = iteration;
            break;
        }
    }
    ensure!(iterations > 0, "nonnegative fit did not converge");
    let output = hdf5::File::create_excl(Path::new(&args[2]))?;
    output
        .new_dataset_builder()
        .with_data(&order)
        .create("healpix_order")?;
    output
        .new_dataset_builder()
        .with_data(&index)
        .create("nested_index")?;
    save_vec(&output, "surface_power", &estimate)?;
    save_vec(&output, "predicted_power", &prediction)?;
    save_vec(
        &output,
        "residual_power",
        &observed
            .iter()
            .zip(prediction)
            .map(|(y, p)| y - p)
            .collect::<Vec<_>>(),
    )?;
    println!("Converged in {iterations} iterations for {n} HEALPix cells and {m} measurements");
    Ok(())
}
