//! Combine MPI row shards using global NESTED HEALPix IDs.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};
use std::{collections::BTreeSet, path::Path};
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 3,
        "usage: join-response-shards RUN_DIRECTORY RANK_COUNT"
    );
    let root = Path::new(&args[1]);
    let ranks = args[2].parse::<usize>()?;
    let mut offsets = vec![0u64];
    let mut columns = Vec::new();
    let mut response = Vec::new();
    let mut group = Vec::new();
    let mut measurements = [Vec::new(), Vec::new(), Vec::new()];
    let fields = ["observed_power", "expected_noise_power", "inverse_variance"];
    let mut order = None;
    let mut layout = None;
    for rank in 0..ranks {
        let shard = hdf5::File::open(root.join(format!("response-{rank:03}.h5")))?;
        ensure!(shard.dataset("mpi_layout")?.read_raw::<u64>()? == [rank as u64, ranks as u64]);
        if shard.link_exists("sector_centers") {
            let metadata = (
                read_vec(&shard, "sector_centers")?,
                read_vec(&shard, "doppler_observation_bounds")?,
            );
            ensure!(
                layout.get_or_insert_with(|| metadata.clone()) == &metadata,
                "inconsistent sector layout"
            );
        }
        let ids = shard.dataset("nested_index")?.read_raw::<u64>()?;
        let orders = shard.dataset("healpix_order")?.read_raw::<u8>()?;
        ensure!(ids.len() == orders.len());
        for value in orders {
            ensure!(
                *order.get_or_insert(value) == value,
                "inconsistent HEALPix orders"
            );
        }
        let col = shard.dataset("column_indices")?.read_raw::<usize>()?;
        let values = read_vec(&shard, "power_response")?;
        let local = shard.dataset("row_offsets")?.read_raw::<u64>()?;
        let groups = shard.dataset("measurement_group")?.read_raw::<u8>()?;
        ensure!(
            col.len() == values.len()
                && local.len() == groups.len() + 1
                && local[0] == 0
                && local.last() == Some(&(col.len() as u64))
                && local.windows(2).all(|w| w[0] <= w[1])
                && col.iter().all(|&j| j < ids.len())
        );
        let base = columns.len() as u64;
        offsets.extend(local.into_iter().skip(1).map(|i| base + i));
        columns.extend(col.into_iter().map(|j| ids[j]));
        response.extend(values);
        for (name, combined) in fields.iter().zip(&mut measurements) {
            let values = read_vec(&shard, name)?;
            ensure!(values.len() == groups.len());
            combined.extend(values);
        }
        group.extend(groups);
    }
    let ids: Vec<_> = columns
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    for j in &mut columns {
        *j = ids.binary_search(j).unwrap() as u64;
    }
    let out = hdf5::File::create_excl(root.join("all-sector-pilot-matrix.h5"))?;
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
        .with_data(&vec![
            order.ok_or_else(|| anyhow::anyhow!("empty matrix"))?;
            ids.len()
        ])
        .create("healpix_order")?;
    out.new_dataset_builder()
        .with_data(&group)
        .create("measurement_group")?;
    if let Some((centers, bounds)) = layout {
        save_vec(&out, "sector_centers", &centers)?;
        save_vec(&out, "doppler_observation_bounds", &bounds)?;
    }
    save_vec(&out, "power_response", &response)?;
    for (name, data) in fields.iter().zip(&measurements) {
        save_vec(&out, name, data)?;
    }
    println!(
        "Joined {ranks} ranks: {} rows, {} cells, {} nonzeros",
        group.len(),
        ids.len(),
        response.len()
    );
    Ok(())
}
