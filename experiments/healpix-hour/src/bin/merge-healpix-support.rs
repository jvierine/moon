//! Merge a sparse fine-grid response into symmetric NESTED HEALPix parents.
//! Group IDs identify independent acquisition windows, not focus views.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec};
use std::{
    collections::{BTreeMap, HashMap},
    path::Path,
};

fn select_cells(
    order: u8,
    id: u64,
    fine_order: u8,
    support: &[HashMap<u64, u64>],
    minimum: u32,
    selected: &mut Vec<(u8, u64, u8)>,
) {
    let mask = support[order as usize].get(&id).copied().unwrap_or(0);
    if mask.count_ones() < minimum {
        return;
    }
    let children = (id * 4)..(id * 4 + 4);
    let merge = order == fine_order
        || children.clone().any(|child| {
            let count = support[(order + 1) as usize]
                .get(&child)
                .copied()
                .unwrap_or(0)
                .count_ones();
            count > 0 && count < minimum
        });
    if merge {
        selected.push((order, id, mask.count_ones() as u8));
    } else {
        for child in children {
            select_cells(order + 1, child, fine_order, support, minimum, selected);
        }
    }
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    ensure!(
        args.len() == 3,
        "usage: merge-healpix-support FINE_MATRIX.h5 ADAPTIVE_MATRIX.h5"
    );
    let input = hdf5::File::open(Path::new(&args[1]))?;
    let order = input.dataset("healpix_order")?.read_raw::<u8>()?;
    let ids = input.dataset("nested_index")?.read_raw::<u64>()?;
    ensure!(!ids.is_empty() && ids.len() == order.len() && order[0] <= 29);
    let fine = order[0];
    ensure!(
        order.iter().all(|&x| x == fine),
        "input must use a single fine order"
    );
    ensure!(ids.iter().all(|&id| id < (12u64 << (2 * fine))));
    ensure!(
        ids.iter()
            .copied()
            .collect::<std::collections::HashSet<_>>()
            .len()
            == ids.len()
    );
    let offsets = input.dataset("row_offsets")?.read_raw::<usize>()?;
    let col = input.dataset("column_indices")?.read_raw::<usize>()?;
    let response = read_vec(&input, "power_response")?;
    let group = input.dataset("measurement_group")?.read_raw::<u8>()?;
    let weight = read_vec(&input, "inverse_variance")?;
    let power = read_vec(&input, "observed_power")?;
    let noise = read_vec(&input, "expected_noise_power")?;
    let m = group.len();
    ensure!(
        offsets.len() == m + 1
            && offsets[0] == 0
            && offsets[m] == col.len()
            && col.len() == response.len()
    );
    ensure!(offsets.windows(2).all(|w| w[0] <= w[1]) && col.iter().all(|&j| j < ids.len()));
    ensure!(
        weight.len() == m && power.len() == m && noise.len() == m && group.iter().all(|&g| g < 64)
    );
    ensure!(response
        .iter()
        .chain(&weight)
        .all(|&v| v.is_finite() && v >= 0.));
    let mut fine_masks = vec![0u64; ids.len()];
    for i in 0..m {
        if weight[i] == 0. {
            continue;
        }
        for k in offsets[i]..offsets[i + 1] {
            if response[k] > 0. {
                fine_masks[col[k]] |= 1u64 << group[i];
            }
        }
    }
    let mut support = vec![HashMap::new(); fine as usize + 1];
    for (&id, &mask) in ids.iter().zip(&fine_masks) {
        if mask == 0 {
            continue;
        }
        for o in 0..=fine {
            *support[o as usize]
                .entry(id >> (2 * (fine - o)))
                .or_insert(0) |= mask;
        }
    }
    let mut selected = Vec::new();
    for id in 0..12 {
        select_cells(0, id, fine, &support, 5, &mut selected);
    }
    ensure!(
        !selected.is_empty(),
        "no cells with at least five acquisition windows"
    );
    let lookup: HashMap<_, _> = selected
        .iter()
        .enumerate()
        .map(|(j, &(o, id, _))| ((o, id), j as u64))
        .collect();
    let assignment: Vec<_> = ids
        .iter()
        .zip(&fine_masks)
        .map(|(&id, &mask)| {
            if mask == 0 {
                None
            } else {
                (0..=fine)
                    .rev()
                    .find_map(|o| lookup.get(&(o, id >> (2 * (fine - o)))).copied())
            }
        })
        .collect();
    let mut out_offsets = vec![0u64];
    let mut out_columns = Vec::new();
    let mut out_response = Vec::new();
    let mut retained = Vec::new();
    for i in 0..m {
        if weight[i] == 0. {
            continue;
        }
        let mut row = BTreeMap::new();
        for k in offsets[i]..offsets[i + 1] {
            if response[k] > 0. {
                if let Some(j) = assignment[col[k]] {
                    *row.entry(j).or_insert(0.) += response[k];
                }
            }
        }
        if row.is_empty() {
            continue;
        }
        for (j, value) in row {
            out_columns.push(j);
            out_response.push(value);
        }
        out_offsets.push(out_columns.len() as u64);
        retained.push(i);
    }
    let out = hdf5::File::create_excl(Path::new(&args[2]))?;
    out.new_dataset_builder()
        .with_data(&out_offsets)
        .create("row_offsets")?;
    out.new_dataset_builder()
        .with_data(&out_columns)
        .create("column_indices")?;
    out.new_dataset_builder()
        .with_data(&selected.iter().map(|x| x.0).collect::<Vec<_>>())
        .create("healpix_order")?;
    out.new_dataset_builder()
        .with_data(&selected.iter().map(|x| x.1).collect::<Vec<_>>())
        .create("nested_index")?;
    out.new_dataset_builder()
        .with_data(&selected.iter().map(|x| x.2).collect::<Vec<_>>())
        .create("measurement_group_count")?;
    out.new_dataset_builder()
        .with_data(&retained.iter().map(|&i| group[i]).collect::<Vec<_>>())
        .create("measurement_group")?;
    save_vec(&out, "power_response", &out_response)?;
    for (name, data) in [
        ("observed_power", power),
        ("expected_noise_power", noise),
        ("inverse_variance", weight),
    ] {
        save_vec(
            &out,
            name,
            &retained.iter().map(|&i| data[i]).collect::<Vec<_>>(),
        )?;
    }
    println!(
        "{} fine cells with references, {} adaptive cells, {} retained rows",
        fine_masks.iter().filter(|&&v| v != 0).count(),
        selected.len(),
        retained.len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weak_siblings_merge_and_empty_children_are_omitted() {
        let mut support = vec![HashMap::new(); 2];
        support[0].insert(0, 0b11111);
        support[1].insert(0, 0b00111);
        support[1].insert(1, 0b11000);
        let mut cells = Vec::new();
        select_cells(0, 0, 1, &support, 5, &mut cells);
        assert_eq!(cells, [(0, 0, 5)]);

        support[1].insert(0, 0b11111);
        support[1].remove(&1);
        cells.clear();
        select_cells(0, 0, 1, &support, 5, &mut cells);
        assert_eq!(cells, [(1, 0, 5)]);
    }
}
