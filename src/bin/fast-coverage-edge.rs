//! Measure power steps across the boundary between original coverage and supplemental patches.
use anyhow::{ensure, Result};
use lunar_sar::text;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[allow(dead_code)]
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 4,
        "fast-coverage-edge ORIGINAL_WIDE_H5 RELEASE_WIDE_H5 OUT"
    );
    let old = hdf5::File::open(&a[1])?
        .dataset("contributing_dwells")?
        .read_raw::<u16>()?;
    let h = hdf5::File::open(&a[2])?;
    let power = [
        h.dataset("oc_sigma0")?.read_raw::<f32>()?,
        h.dataset("sc_sigma0")?.read_raw()?,
    ];
    ensure!(old.len() == N * N && power.iter().all(|p| p.len() == old.len()));
    let mut blocks = std::collections::BTreeMap::<(usize, usize), [f64; 5]>::new();
    for y in 5..N - 5 {
        for x in 5..N - 5 {
            let k = y * N + x;
            for step in [1, N] {
                if (old[k] == 0) == (old[k + step] == 0) {
                    continue;
                }
                let i = k + step;
                let sign = if old[k] == 0 { -1 } else { 1 };
                let mut sums = [[0.; 2]; 2];
                let mut valid = true;
                for j in 0..4 {
                    let (a, b) = if sign > 0 {
                        (i + j * step, k - j * step)
                    } else {
                        (k - j * step, i + j * step)
                    };
                    if old[a] != 0 || old[b] == 0 {
                        valid = false;
                        break;
                    }
                    for ch in 0..2 {
                        let (u, v) = (power[ch][a], power[ch][b]);
                        if !(u.is_finite() && v.is_finite()) {
                            valid = false;
                            break;
                        }
                        sums[ch][0] += f64::from(u);
                        sums[ch][1] += f64::from(v);
                    }
                }
                if valid {
                    let b = blocks.entry((x / 32, y / 32)).or_default();
                    b[0] += 1.;
                    for ch in 0..2 {
                        b[1 + ch * 2] += sums[ch][0];
                        b[2 + ch * 2] += sums[ch][1];
                    }
                }
            }
        }
    }
    let mut rows = vec![];
    let mut diff: [Vec<f64>; 2] = Default::default();
    for ((i, j), v) in blocks {
        if v[0] < 16. || v[1..].iter().any(|x| *x <= 0.) {
            continue;
        }
        let gaps = [10. * (v[1] / v[2]).log10(), 10. * (v[3] / v[4]).log10()];
        for ch in 0..2 {
            diff[ch].push(gaps[ch]);
        }
        rows.extend([
            i as f64 * 32. + 16. - 2600.,
            j as f64 * 32. + 16. - 2600.,
            v[0],
            gaps[0],
            gaps[1],
        ]);
    }
    ensure!(!rows.is_empty());
    for (ch, v) in diff.iter_mut().enumerate() {
        v.sort_unstable_by(f64::total_cmp);
        let n = v.len();
        println!("{} {n} boundary blocks, signed gap side minus original P10/median/P90 {:+.2}/{:+.2}/{:+.2} dB",["OC","SC"][ch],v[n/10],v[n/2],v[9*n/10]);
    }
    let out = hdf5::File::create_excl(&a[3])?;
    out.new_dataset::<f64>()
        .shape((rows.len() / 5, 5))
        .create("east_north_km_boundary_edges_oc_sc_step_db")?
        .write_raw(&rows)?;
    text(&out,"method","Four consecutive signed 1 km cells along either side of the original mask transition, summed in linear power. At least 16 measured edges per 32 km block. Terrain on the two sides can differ.")?;
    Ok(())
}
