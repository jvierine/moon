//! Compare separate FAST pointings on held-out terrain, including the delay-Doppler fold.
use anyhow::{ensure, Result};
use lunar_sar::text;
use std::{collections::BTreeMap, path::Path};
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
#[allow(dead_code)]
#[path = "fast_support/dwell.rs"]
mod dwell;
#[allow(dead_code)]
#[path = "fast_support/fold.rs"]
mod fold;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 5 || a.len() == 6,
        "fast-pair-closure TRAINING_H5 DATA_ROOT WINDOWS OUT_H5 [FINITE_CELL_AREAS]"
    );
    let h = hdf5::File::open(&a[1])?;
    let data = h
        .dataset("heldout_dwell_xy_measured_predicted_oc_sc_db")?
        .read_raw::<f64>()?;
    let root = Path::new(&a[2]);
    let mut times: Vec<(String, f64, f64)> = std::fs::read_to_string(&a[3])?
        .lines()
        .map(|line| {
            let w: Vec<_> = line.split_whitespace().collect();
            Ok((String::from("20221018"), w[1].parse()?, w[2].parse()?))
        })
        .collect::<Result<_>>()?;
    ensure!(times.len() == 12);
    times.push(("20221020".into(), 0., 6400.));
    let mut endpoints = Vec::new();
    for (day, start, end) in times {
        let f = hdf5::File::open(root.join(format!("root-{day}/sector-states.h5")))?;
        let mut v: Vec<_> = views(&f)?
            .into_iter()
            .filter(|(t, _)| *t >= start && *t <= end)
            .collect();
        v.sort_by(|x, y| x.0.total_cmp(&y.0));
        ensure!(v.len() > 2);
        endpoints.push((v[0].1, v.last().unwrap().1));
    }
    let mut area = BTreeMap::new();
    if let Some(path) = a.get(5) {
        let h = hdf5::File::open(path)?;
        let rows = h
            .dataset("dwell_x_y_fold_km_point_area_km2_finite_area_km2_ratio_db")?
            .read_raw::<f64>()?;
        for r in rows.chunks_exact(7) {
            let i = ((r[1] + 2600.) / 32.).floor() as usize;
            let j = ((r[2] + 2600.) / 32.).floor() as usize;
            area.insert((r[0] as usize, i, j), -r[6]);
        }
    }
    let mut direct_test = Vec::new();
    let mut blocks = BTreeMap::new();
    for row in data.chunks_exact(7) {
        blocks
            .entry((row[1] as usize, row[2] as usize))
            .or_insert_with(Vec::new)
            .push((row[0] as usize, [row[3], row[5]], [row[4], row[6]]));
    }
    let transfer = dwell::Transfer::load(&h)?;
    let mut records = Vec::new();
    let mut bins: Vec<[Vec<f64>; 4]> = (0..4).map(|_| Default::default()).collect();
    let mut signed: Vec<[Vec<f64>; 2]> = (0..24).map(|_| Default::default()).collect();
    for ((i, j), r) in blocks {
        let cell = (32 * j + 16) * N + 32 * i + 16;
        let p = pos((32 * i + 16) as f64 - 2600., (32 * j + 16) as f64 - 2600.);
        for n in 0..r.len() {
            for m in n + 1..r.len() {
                let (d, q) = (r[n], r[m]);
                let distance = |k: usize| {
                    let (a, b) = endpoints[k];
                    R * fold::sine(p, a, b).asin()
                };
                let nearest = distance(d.0).min(distance(q.0));
                let class = if nearest < 50. {
                    1
                } else if nearest < 150. {
                    2
                } else {
                    3
                };
                let fd = distance(d.0);
                let fq = distance(q.0);
                if fd.max(fq) > 200.
                    && nearest < 165.
                    && ((fd < fq && d.0 < 12) || (fq < fd && q.0 < 12))
                {
                    let sign = if fd < fq { -1. } else { 1. };
                    let cd = transfer.apply(d.0, cell, [1.; 2]);
                    let cq = transfer.apply(q.0, cell, [1.; 2]);
                    let excess: [f64; 2] = std::array::from_fn(|ch| {
                        sign * ((d.1[ch] - q.1[ch]) - 10. * (cd[ch] / cq[ch]).log10())
                    });
                    let withheld = ((i / 6 + 2 * (j / 6)) % 5) == 0;
                    if withheld {
                        if let (Some(&gd), Some(&gq)) =
                            (area.get(&(d.0, i, j)), area.get(&(q.0, i, j)))
                        {
                            let near_minus_far = -sign * (gd - gq);
                            direct_test.push((nearest, excess, near_minus_far));
                        }
                    }
                    records.push((nearest, withheld, excess));
                }
                if fd.max(fq) > 200. && nearest < 120. {
                    let sign = if fd < fq { -1. } else { 1. };
                    for ch in 0..2 {
                        let excess = sign * ((d.1[ch] - d.2[ch]) - (q.1[ch] - q.2[ch]));
                        signed[(nearest / 5.) as usize][ch].push(excess);
                    }
                }
                for ch in 0..2 {
                    let before = d.1[ch] - q.1[ch];
                    let after = before - d.2[ch] + q.2[ch];
                    for k in [0, class] {
                        bins[k][2 * ch].push(before.abs());
                        bins[k][2 * ch + 1].push(after.abs());
                    }
                }
            }
        }
    }
    let h = hdf5::File::create_excl(&a[4])?;
    let mut profile = Vec::new();
    for (k, pols) in signed.iter_mut().enumerate() {
        for (ch, v) in pols.iter_mut().enumerate() {
            if v.is_empty() {
                continue;
            }
            v.sort_unstable_by(f64::total_cmp);
            let med = v[v.len() / 2];
            profile.extend([
                k as f64 * 5. + 2.5,
                ch as f64,
                v.len() as f64,
                med,
                v[v.len() / 10],
                v[v.len() * 9 / 10],
            ]);
            println!(
                "fold {:3} km ch {ch} signed excess {med:+.2} dB pairs {}",
                5 * k,
                v.len()
            );
        }
    }
    h.new_dataset::<f64>()
        .shape((profile.len() / 6, 6))
        .create("fold_distance_km_pol_count_near_minus_far_p50_p10_p90_db")?
        .write_raw(&profile)?;
    let mut out = Vec::new();
    for (k, channels) in bins.iter_mut().enumerate() {
        for (i, v) in channels.iter_mut().enumerate() {
            ensure!(!v.is_empty());
            v.sort_unstable_by(f64::total_cmp);
            let z = |p: f64| v[((v.len() - 1) as f64 * p).round() as usize];
            out.extend([
                k as f64,
                (i / 2) as f64,
                (i % 2) as f64,
                v.len() as f64,
                z(0.5),
                z(0.9),
                z(0.99),
            ]);
            println!(
                "{} {} {} n={} median {:.2} P90 {:.2} P99 {:.2} dB",
                ["All", "Within 50 km", "50–150 km", "Beyond 150 km"][k],
                ["OC", "SC"][i / 2],
                ["before", "after"][i % 2],
                v.len(),
                z(0.5),
                z(0.9),
                z(0.99)
            );
        }
    }
    h.new_dataset::<f64>()
        .shape((out.len() / 7, 7))
        .create("group_pol_stage_count_median_p90_p99_abs_db")?
        .write_raw(&out)?;
    // Fit the narrow geometry-dependent residual to common terrain. Withhold 192 km
    // spatial blocks and use a shared gain in both channels to preserve polarization.
    let distance = vec![0., 12., 24., 36., 48., 60., 75., 90., 110., 135., 165.];
    let mut db = Vec::new();
    for &centre in &distance {
        let mut values = Vec::new();
        for &(r, test, v) in &records {
            if test || (r - centre).abs() > 24. {
                continue;
            }
            let w = (-0.5 * ((r - centre) / 8.).powi(2)).exp();
            values.push((0.5 * (v[0] + v[1]), w));
        }
        ensure!(values.len() > 30);
        values.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let half = 0.5 * values.iter().map(|v| v.1).sum::<f64>();
        let mut sum = 0.;
        let mut median = 0.;
        for (v, w) in values {
            sum += w;
            if sum >= half {
                median = v;
                break;
            }
        }
        db.push(-median * ((165. - centre) / 30.).clamp(0., 1.));
    }
    let response = fold::Response { distance, db };
    lunar_sar::save_vec(&h, "distance_km", &response.distance)?;
    lunar_sar::save_vec(&h, "shared_power_correction_db", &response.db)?;
    for &(lo, hi) in &[(0., 15.), (15., 50.), (50., 165.)] {
        for ch in 0..2 {
            let mut before = vec![];
            let mut after = vec![];
            for &(r, test, v) in &records {
                if test && r >= lo && r < hi {
                    before.push(v[ch].abs());
                    after.push((v[ch] + response.at(r)).abs());
                }
            }
            before.sort_unstable_by(f64::total_cmp);
            after.sort_unstable_by(f64::total_cmp);
            let n = before.len();
            ensure!(n > 30);
            println!("Separate 192 km holdout {lo}..{hi} km channel {ch} n={n}: median {:.2} -> {:.2}, P90 {:.2} -> {:.2} dB",before[n/2],after[n/2],before[n*9/10],after[n*9/10]);
        }
    }
    if !area.is_empty() {
        let mut results = Vec::new();
        for (lo, hi) in [(0., 5.), (5., 15.), (15., 50.), (50., 165.)] {
            for ch in 0..2 {
                for stage in 0..3 {
                    let mut v: Vec<_> = direct_test
                        .iter()
                        .filter(|(r, _, _)| *r >= lo && *r < hi)
                        .map(|(r, p, g)| (p[ch] + [0., *g, response.at(*r)][stage]).abs())
                        .collect();
                    ensure!(v.len() > 10);
                    v.sort_by(f64::total_cmp);
                    let n = v.len();
                    let m = v[n / 2];
                    let p90 = v[n * 9 / 10];
                    results.extend([lo, hi, ch as f64, stage as f64, n as f64, m, p90]);
                    println!("Area check {lo:.0}..{hi:.0} km {} {} {n} pairs median/P90 {m:.2}/{p90:.2} dB",["OC","SC"][ch],["baseline","finite bin","repeat correction"][stage]);
                }
            }
        }
        h.new_dataset::<f64>()
            .shape((results.len() / 7, 7))
            .create("area_validation_km_lo_hi_pol_model_n_abs_median_p90_db")?
            .write_raw(&results)?;
        text(&h,"area_validation","Withheld geographic repeats within October 18, far comparison beyond 200 km. Stages 0 uncorrected, 1 point-to-finite single-branch area ratio at the block centre, 2 empirical shared repeat correction. Measurements are 32 km block averages.")?;
    }
    println!("Fold response dB {:?}", response.db);
    text(&h,"method","Pairwise dB difference between distinct dwells on the same 32 km terrain block. Common reference cancels algebraically. Both predictions exclude that spatial fold during the relative gain transfer fit. Earlier absolute and beam calibrations are shared. Each pair counted once. Distance to the closest of the two spherical delay-Doppler folds.")?;
    Ok(())
}
