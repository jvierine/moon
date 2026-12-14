//! Combine georeferenced FAST power maps in linear units on a 1 km Lambert equal-area grid.
use anyhow::{ensure, Context, Result};
use lunar_sar::{read_vec, save_vec, text};
use std::path::Path;
#[allow(dead_code)]
#[path = "patch_support/scatter.rs"]
mod scatter;
#[path = "fast_support/surface.rs"]
mod surface;
use surface::*;
#[path = "fast_support/dwell.rs"]
mod dwell;
#[path = "fast_support/gain.rs"]
mod gain;
#[path = "fast_support/noise.rs"]
mod noise;
#[path = "fast_support/tx.rs"]
mod tx;

#[path = "fast_support/common_aperture.rs"]
mod common_aperture;
#[allow(dead_code)]
#[path = "fast_support/fold.rs"]
mod fold;
type Supplemental = std::collections::HashMap<usize, ([f64; 2], f64)>;
fn sparse(dir: Option<&String>, name: &str) -> Result<Supplemental> {
    let mut data = Supplemental::new();
    let Some(dirs) = dir else { return Ok(data) };
    for dir in std::env::split_paths(dirs) {
        let path = dir.join(format!("{name}.h5"));
        if !path.exists() {
            continue;
        }
        let h = hdf5::File::open(path)?;
        let i = h.dataset("index")?.read_raw::<u32>()?;
        let oc = h.dataset("oc_power")?.read_raw::<f32>()?;
        let sc = h.dataset("sc_power")?.read_raw::<f32>()?;
        let wt = if h.link_exists("footprint_weight") {
            h.dataset("footprint_weight")?.read_raw()?
        } else {
            vec![1f32; i.len()]
        };
        ensure!(i.len() == oc.len() && i.len() == sc.len() && i.len() == wt.len());
        for j in 0..i.len() {
            let k = i[j] as usize;
            ensure!(
                k < N * N && wt[j] > 0. && wt[j] <= 1. && oc[j].is_finite() && sc[j].is_finite()
            );
            ensure!(
                data.insert(k, ([f64::from(oc[j]), f64::from(sc[j])], f64::from(wt[j])))
                    .is_none(),
                "duplicate cell for {name}"
            );
        }
    }
    Ok(data)
}
/// Combine two images of the same pulse aperture once, preserving signed power.
fn join(
    original: [f64; 2],
    edge: f64,
    extra: Option<([f64; 2], f64)>,
    scale: [f64; 2],
) -> ([f64; 2], f64) {
    let Some((raw, footprint)) = extra else {
        return (original, edge);
    };
    let w = (1. - edge) * footprint;
    let support = edge + w;
    (
        std::array::from_fn(|ch| (edge * original[ch] + w * raw[ch] * scale[ch]) / support),
        support,
    )
}
fn cell_pos(k: usize) -> V {
    pos(
        (k % N) as f64 - HALF as f64 + 0.5,
        (k / N) as f64 - HALF as f64 + 0.5,
    )
}

#[derive(Clone, Copy, Default)]
struct Sum {
    p: [f32; 2],
    w: f32,
    looks: u16,
}
impl Sum {
    fn add(&mut self, p: [f64; 2], w: f64, id: usize) {
        for (s, v) in self.p.iter_mut().zip(p) {
            *s += (v * w) as f32
        }
        self.w += w as f32;
        self.looks |= 1 << id
    }
}
fn main() -> Result<()> {
    let mut a: Vec<_> = std::env::args().collect();
    let fold_response = if a.len() >= 3 && a[a.len() - 2] == "--fold-response" {
        let path = a.pop().unwrap();
        a.pop();
        Some(fold::Response::load(&path)?)
    } else {
        None
    };
    ensure!(a.len()==8 || a.len()==12 || a.len()==13,"fast-wide-mosaic DATA_ROOT BASE_GAIN OVERLAP_GAIN SOUTH_TX_H5 REFERENCE_DIR WINDOWS OUT_H5 [SPARSE_DIR OFFECHO_DIR KERNEL_DIR CSPICE_LIB]");
    let base = Path::new(&a[1]);
    let gain = gain::Gain::open(&a[2], &a[3])?;
    let all = ["20221018", "20221020"].map(|day| -> Result<_> {
        let h = hdf5::File::open(base.join(format!("root-{day}/sector-states.h5")))?;
        let span = read_vec(&h, "span_s")?[0];
        let mut v = views(&h)?;
        v.retain(|(t, _)| *t <= span);
        Ok(v)
    });
    let [v18, v20] = all;
    let v18 = v18?;
    let v20: Vec<_> = v20?.into_iter().filter(|(t, _)| *t <= 6400.).collect();
    let laws = ["20221018", "20221020"].map(|day| -> Result<_> {
        read_vec(
            &hdf5::File::open(base.join(format!("root-{day}/scattering-law.h5")))?,
            "parameters",
        )
    });
    let [l18, l20] = laws;
    let mut l18 = l18?;
    let mut l20 = l20?;
    scatter::complete_end_bins(&mut l18)?;
    scatter::complete_end_bins(&mut l20)?;
    let windows = std::fs::read_to_string(&a[6])?;
    let transfer = a
        .get(12)
        .map(|p| -> Result<_> { dwell::Transfer::load(&hdf5::File::open(p)?) })
        .transpose()?;
    let mut comparison = common_aperture::Comparison::default();
    let mut training = dwell::Training::new();
    let mut sums = vec![Sum::default(); N * N];
    let mut dwells = Vec::new();
    let mut dates = Vec::new();
    for (d, line) in windows.lines().filter(|s| !s.trim().is_empty()).enumerate() {
        let mut words = line.split_whitespace();
        let name = words.next().context("name")?;
        let start = words.next().context("start")?.parse::<f64>()?;
        let end = words.next().context("end")?.parse::<f64>()?;
        let frames: Vec<_> = v18
            .iter()
            .filter(|(t, _)| *t >= start && *t <= end)
            .map(|(_, v)| *v)
            .collect();
        ensure!(!frames.is_empty() && d < 12);
        let mean = std::array::from_fn(|i| {
            frames.iter().map(|v| v.rx[i]).sum::<f64>() / frames.len() as f64
        });
        let ref45 = scatter::law(45., &l18);
        let mut timed: Vec<_> = v18
            .iter()
            .filter(|(t, _)| *t >= start && *t <= end)
            .collect();
        timed.sort_by(|a, b| a.0.total_cmp(&b.0));
        let correct_fold = |p: V, power: [f64; 2]| {
            if let Some(response) = &fold_response {
                let km = R * fold::sine(p, timed[0].1, timed.last().unwrap().1).asin();
                let v = 10f64.powf(response.at(km) / 10.);
                power.map(|z| z * v)
            } else {
                power
            }
        };
        let floor = a
            .get(9)
            .map(|dir| {
                noise::Floor::new(
                    &Path::new(dir).join("20221018/controls").join(name),
                    &v18,
                    start,
                    end,
                    430219300.,
                )
            })
            .transpose()?;
        let m = Raster::open(
            &base.join(format!("o18raw/cmp-{name}.h5")),
            ["oc_power", "sc_power"],
        )?;
        ensure!(m.dx == 1.);
        let edges = dwell::edge_distance(&m);
        let mut supplement = sparse(a.get(8), name)?;
        for (i, (&oc, &sc)) in m.p[0].iter().zip(&m.p[1]).enumerate() {
            if !(oc.is_finite() && sc.is_finite()) {
                continue;
            }
            let (x, y) = m.coords(i);
            let p = pos(x, y);
            if !frames.iter().any(|v| visible(p, *v)) {
                continue;
            }
            let (scale, w) = gain.correction(d, p);
            let law = restore(p, mean, &l18, ref45);
            let density = floor.as_ref().map_or(0., |f| f.density(p));
            let factors = std::array::from_fn(|ch| {
                ([oc, sc][ch] as f64 * law - floor.as_ref().map_or(0., |f| f.level[ch] * density))
                    * scale[ch]
            });
            if let Some(k) = cell(x, y) {
                let extra = supplement.remove(&k);
                let edge = dwell::taper(edges[i]);
                let gain = scale.map(|g| g * law);
                comparison.add(d, k, factors, extra, gain, edge);
                let (factors, support) = join(factors, edge, extra, gain);
                let w = w * support * floor.as_ref().map_or(1., |f| f.fold_weight(p));
                training.add(d, k, factors, w);
                sums[k].add(
                    correct_fold(
                        p,
                        transfer
                            .as_ref()
                            .map_or(factors, |f| f.apply(d, k, factors)),
                    ),
                    w,
                    d,
                )
            }
        }
        for (k, (raw, footprint)) in supplement {
            let p = cell_pos(k);
            if !frames.iter().any(|v| visible(p, *v)) {
                continue;
            }
            let (scale, w) = gain.correction(d, p);
            let law = restore(p, mean, &l18, ref45);
            let power = std::array::from_fn(|ch| raw[ch] * law * scale[ch]);
            let w = w * footprint * floor.as_ref().map_or(1., |f| f.fold_weight(p));
            training.add(d, k, power, w);
            sums[k].add(
                correct_fold(p, transfer.as_ref().map_or(power, |f| f.apply(d, k, power))),
                w,
                d,
            );
        }
        eprintln!("Combined {name}");
        dwells.push(name.to_owned());
        dates.push(frames);
    }
    ensure!(dwells.len() == 12);
    let mut south = Raster::open(Path::new(&a[4]), ["oc_power", "sc_power"])?;
    let south_ctr = direction(2.17, -78.52);
    let mean: V =
        std::array::from_fn(|i| v20.iter().map(|(_, v)| v.rx[i]).sum::<f64>() / v20.len() as f64);
    let ref45 = scatter::law(45., &l20);
    let angular = |p: V| {
        let delta = minus(p, south_ctr);
        let v = mean.map(|v| v / dot(mean, mean).sqrt());
        (dot(delta, delta) - dot(delta, v).powi(2)).max(0.).sqrt() * R
    };
    if let Some(dir) = a.get(9) {
        let floor = noise::Floor::new(
            &Path::new(dir).join("20221020/controls/A"),
            &v20,
            0.,
            6400.,
            430219300.,
        )?;
        let spice = lunar_sar::spice::Spice::new(&a[11], Path::new(&a[10]), "de440s.bsp")?;
        let st = hdf5::File::open(base.join("centres/20221020-A.h5"))?;
        let tx = tx::Transmit::new(&spice, 430219300., &read_vec(&st, "utc_start_end_s")?)?;
        let nx = south.w.div_ceil(16) + 1;
        let ny = (south.p[0].len() / south.w).div_ceil(16) + 1;
        let table: Vec<_> = (0..nx * ny)
            .map(|k| {
                tx.gain(
                    pos(
                        south.x + (16 * (k % nx)) as f64,
                        south.y + (16 * (k / nx)) as f64,
                    )
                    .map(|v| v * R),
                )
            })
            .collect();
        for k in 0..south.p[0].len() {
            if !south.p[0][k].is_finite() {
                continue;
            }
            let (x, y) = south.coords(k);
            let p = pos(x, y);
            let (it, jt) = (
                ((k % south.w) as f64 + 0.5) / 16.,
                ((k / south.w) as f64 + 0.5) / 16.,
            );
            let idx = (jt.floor() as usize) * nx + it.floor() as usize;
            let (u, v) = (it.fract(), jt.fract());
            let tg = (1. - v) * ((1. - u) * table[idx] + u * table[idx + 1])
                + v * ((1. - u) * table[idx + nx] + u * table[idx + nx + 1]);
            let den = floor.density(p) / (tg * restore(p, mean, &l20, ref45));
            for ch in 0..2 {
                south.p[ch][k] -= (floor.level[ch] * den) as f32;
            }
        }
    }
    // Anchor the south-pole beam to local archive-calibrated patches. Fit the off-axis
    // response using matched blocks from the overlapping 18 October observations.
    let mut local: [Vec<f64>; 2] = Default::default();
    for name in [
        "0-moretus.h5",
        "20221020-A-4-spole.h5",
        "20221020-A-5-spole.h5",
    ] {
        let f = Path::new(&a[5]).join(name);
        let patch = Raster::open(&f, ["oc_sigma0", "sc_sigma0"])?;
        let ll = read_vec(&hdf5::File::open(&f)?, "centre_lon_lat_deg")?;
        let centre = direction(ll[0], ll[1]);
        let east = direction(ll[0] + 90., 0.);
        let north = direction(ll[0] + 180., 90. - ll[1]);
        let mut sum = [[0.; 2]; 2];
        let mut count = 0;
        for i in (0..patch.p[0].len()).step_by(5) {
            let (x, y) = patch.coords(i);
            let rr = (x * x + y * y) / (R * R);
            let kk = (1. - rr / 4.).sqrt() / R;
            let p = std::array::from_fn(|j| {
                (1. - rr / 2.) * centre[j] + kk * (x * east[j] + y * north[j])
            });
            let (xx, yy) = xy(p);
            let Some(j) = south.at(xx, yy) else { continue };
            if !(0..2).all(|ch| patch.p[ch][i].is_finite() && south.p[ch][j].is_finite()) {
                continue;
            }
            let law = restore(p, mean, &l20, ref45);
            for ch in 0..2 {
                sum[ch][0] += patch.p[ch][i] as f64;
                sum[ch][1] += south.p[ch][j] as f64 * law;
            }
            count += 1
        }
        ensure!(count > 400 && sum.iter().flatten().all(|v| *v > 0.));
        for ch in 0..2 {
            local[ch].push(10. * (sum[ch][0] / sum[ch][1]).log10())
        }
    }
    const BIN: f64 = 150.;
    let mut bins = vec![vec![Vec::<f64>::new(); 2]; 24];
    for row in (0..south.p[0].len() / south.w - 16).step_by(16) {
        for col in (0..south.w - 16).step_by(16) {
            let mut ss = [[0.; 2]; 2];
            let mut n = 0;
            let (x, y) = south.coords((row + 8) * south.w + col + 8);
            let rad = angular(pos(x, y));
            let bin = (rad / BIN) as usize;
            if bin >= bins.len() {
                continue;
            }
            for j in (row..row + 16).step_by(2) {
                for i in (col..col + 16).step_by(2) {
                    let k = j * south.w + i;
                    let (x, y) = south.coords(k);
                    let Some(l) = cell(x, y) else { continue };
                    let a = &sums[l];
                    if a.w < 0.025 || !south.p.iter().all(|c| c[k].is_finite()) {
                        continue;
                    }
                    let p = pos(x, y);
                    let law = restore(p, mean, &l20, ref45);
                    for ch in 0..2 {
                        ss[ch][0] += (a.p[ch] / a.w) as f64;
                        ss[ch][1] += south.p[ch][k] as f64 * law
                    }
                    n += 1;
                }
            }
            if n >= 32 && ss.iter().flatten().all(|s| *s > 0.) {
                for ch in 0..2 {
                    bins[bin][ch].push(10. * (ss[ch][0] / ss[ch][1]).log10())
                }
            }
        }
    }
    let mut knots = vec![0.];
    let mut scales = vec![[median(&mut local[0]), median(&mut local[1])]];
    for (i, rows) in bins.iter_mut().enumerate().skip(1) {
        if rows[0].len() >= 20 {
            knots.push((i as f64 + 0.5) * BIN);
            scales.push([median(&mut rows[0]), median(&mut rows[1])]);
        }
    }
    eprintln!(
        "South transfer offsets: {:?}",
        knots.iter().zip(&scales).collect::<Vec<_>>()
    );
    let curves = [0, 1].map(|ch| scales.iter().map(|v| v[ch]).collect::<Vec<_>>());
    let south_edges = dwell::edge_distance(&south);
    let mut supplement = sparse(a.get(8), "south")?;
    for (i, (&oc, &sc)) in south.p[0].iter().zip(&south.p[1]).enumerate() {
        if !(oc.is_finite() && sc.is_finite()) {
            continue;
        }
        let (x, y) = south.coords(i);
        let p = pos(x, y);
        if !v20.iter().any(|(_, v)| visible(p, *v)) {
            continue;
        }
        let rad = angular(p);
        let law = restore(p, mean, &l20, ref45);
        let g: [f64; 2] = std::array::from_fn(|ch| {
            law * 10f64
                .powf(lunar_sar::interp(&knots, &curves[ch], rad.min(*knots.last().unwrap())) / 10.)
        });
        let power = [oc as f64 * g[0], sc as f64 * g[1]];
        if let Some(k) = cell(x, y) {
            let extra = supplement.remove(&k);
            let edge = dwell::taper(south_edges[i]);
            comparison.add(12, k, power, extra, g, edge);
            let (power, support) = join(power, edge, extra, g);
            let w = (-0.5 * (rad / 280.).powi(2)).exp() * 4. * support;
            training.add(12, k, power, w);
            sums[k].add(
                transfer.as_ref().map_or(power, |f| f.apply(12, k, power)),
                w,
                12,
            )
        }
    }
    for (k, (raw, footprint)) in supplement {
        let p = cell_pos(k);
        if !v20.iter().any(|(_, v)| visible(p, *v)) {
            continue;
        }
        let rad = angular(p);
        let law = restore(p, mean, &l20, ref45);
        let power = std::array::from_fn(|ch| {
            raw[ch]
                * law
                * 10f64.powf(
                    lunar_sar::interp(&knots, &curves[ch], rad.min(*knots.last().unwrap())) / 10.,
                )
        });
        let w = (-0.5 * (rad / 280.).powi(2)).exp() * 4. * footprint;
        training.add(12, k, power, w);
        sums[k].add(
            transfer.as_ref().map_or(power, |f| f.apply(12, k, power)),
            w,
            12,
        );
    }
    let snapshots: Vec<_> = dates
        .into_iter()
        .flatten()
        .chain(v20.iter().map(|(_, v)| *v))
        .collect();
    let mut counts = [0u64; 4];
    let mut reach = vec![0u8; N * N];
    for (i, a) in sums.iter().enumerate() {
        let x = (i % N) as f64 - HALF as f64 + 0.5;
        let y = (i / N) as f64 - HALF as f64 + 0.5;
        let rr = (x * x + y * y) / (R * R);
        if rr > 2.4 {
            continue;
        }
        let p = pos(x, y);
        let inside = rr <= 2.;
        ensure!(
            a.w == 0. || a.p.iter().all(|v| v.is_finite()),
            "nonfinite accumulated power at grid cell {i}"
        );
        if a.w > 0. || snapshots.iter().any(|v| visible(p, *v)) {
            reach[i] = 1;
            counts[0] += 1;
            counts[1] += u64::from(a.w > 0.);
            if inside {
                counts[2] += 1;
                counts[3] += u64::from(a.w > 0.);
            }
        }
    }
    eprintln!(
        "Area km2. Joint horizon {}, focused {}, in reference hemisphere visible {}, focused {}",
        counts[0], counts[1], counts[2], counts[3]
    );
    let h = hdf5::File::create_excl(&a[7])?;
    comparison.save(&h)?;
    if transfer.is_none() {
        let (f, t) = training.fit();
        f.save(&h, &t)?;
        for ch in 0..2 {
            let mut pre: Vec<_> = t.chunks_exact(7).map(|r| r[3 + ch * 2].abs()).collect();
            let mut post: Vec<_> = t
                .chunks_exact(7)
                .map(|r| (r[3 + ch * 2] - r[4 + ch * 2]).abs())
                .collect();
            pre.sort_by(f64::total_cmp);
            post.sort_by(f64::total_cmp);
            if !pre.is_empty() {
                eprintln!("Dwell comparison channel {ch}: {} held-out blocks, median/P90 {:.2}/{:.2} -> {:.2}/{:.2} dB",pre.len(),pre[pre.len()/2],pre[pre.len()*9/10],post[post.len()/2],post[post.len()*9/10]);
            }
        }
    } else {
        save_vec(&h, "dwell_transfer_applied", &[1.])?;
    }
    for (ch, key) in ["oc_sigma0", "sc_sigma0"].into_iter().enumerate() {
        let vals: Vec<_> = sums
            .iter()
            .map(|s| if s.w > 0. { s.p[ch] / s.w } else { f32::NAN })
            .collect();
        h.new_dataset::<f32>()
            .shape((N, N))
            .chunk((100, 100))
            .deflate(2)
            .create(key)?
            .write_raw(&vals)?;
    }
    h.new_dataset::<u16>()
        .shape((N, N))
        .chunk((100, 100))
        .deflate(2)
        .create("contributing_dwells")?
        .write_raw(&sums.iter().map(|s| s.looks).collect::<Vec<_>>())?;
    h.new_dataset::<u8>()
        .shape((N, N))
        .chunk((100, 100))
        .deflate(2)
        .create("bistatic_spherical_horizon")?
        .write_raw(&reach)?;
    for (k, val) in [
        ("x0_km", -f64::from(HALF)),
        ("y0_km", -f64::from(HALF)),
        ("pixel_km", 1.),
    ] {
        save_vec(&h, k, &[val])?
    }
    save_vec(&h, "centre_lon_lat_deg", &[0., -5.])?;
    save_vec(&h, "south_gain_offsets_km", &knots)?;
    for (n, v) in ["south_oc_scale_db", "south_sc_scale_db"]
        .iter()
        .zip(&curves)
    {
        save_vec(&h, n, v)?
    }
    save_vec(
        &h,
        "thermal_floor_subtracted",
        &[if a.len() >= 12 { 1. } else { 0. }],
    )?;
    if let Some(f) = fold_response {
        save_vec(&h, "fold_distance_km", &f.distance)?;
        save_vec(&h, "fold_shared_db", &f.db)?;
        text(&h,"fold_calibration","18 October, shared OC/SC response fitted from repeat measurements of the same terrain, including independent spatial holdout. Local surface ambiguity remains.")?;
    }
    text(&h,"method","Observed-incidence sigma0, relative to 70 cm archive. Thirteen focused dwells. Fixed per-dwell gain and bounded field coefficients. Southern transfer from common terrain. Geometrical weights applied to linear power. Thermal and Doppler mirror contributions can remain, particularly beyond the calibrated beams. The visibility mask tests simultaneous spherical transmit and receive horizons in sampled recorded-dwell geometry.")?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn overlap_preserves_signed_power_and_counts_one_aperture() {
        let original = [-2., 8.];
        let extra = Some(([-1., 4.], 0.5));
        assert_eq!(join(original, 1., extra, [2., 2.]), (original, 1.));
        assert_eq!(join(original, 0., extra, [2., 2.]), (original, 0.5));
        assert_eq!(join(original, 0.5, extra, [2., 2.]), (original, 0.75));
        assert_eq!(join(original, 0.25, None, [1., 1.]), (original, 0.25));
    }
}
