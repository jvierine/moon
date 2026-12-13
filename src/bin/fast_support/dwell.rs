//! Relative calibration from the same terrain observed by different dwells.
use super::surface::*;
use anyhow::{ensure, Result};
const STEP: usize = 32;
const SIDE: usize = N.div_ceil(STEP);
#[derive(Default, Clone, Copy)]
struct Sample {
    sum: [f64; 2],
    weight: f64,
    n: u32,
}
#[derive(Default, Clone, Copy)]
struct Offset {
    db: [f64; 2],
    w: f64,
}
pub struct Training {
    blocks: Vec<Vec<Sample>>,
}
pub struct Transfer {
    coeff: Vec<Vec<[f32; 2]>>,
}
impl Training {
    pub fn new() -> Self {
        Self {
            blocks: vec![vec![Sample::default(); SIDE * SIDE]; 13],
        }
    }
    pub fn add(&mut self, d: usize, index: usize, power: [f64; 2], w: f64) {
        let x = index % N;
        let y = index / N;
        let b = &mut self.blocks[d][(y / STEP) * SIDE + x / STEP];
        b.n += 1;
        b.weight += w;
        for ch in 0..2 {
            b.sum[ch] += power[ch];
        }
    }
    pub fn fit(&self) -> (Transfer, Vec<f64>) {
        let mut obs = vec![vec![Offset::default(); SIDE * SIDE]; 13];
        let mut test = Vec::new();
        for k in 0..SIDE * SIDE {
            // Require nearly complete common terrain to compare dwell means.
            let mut usable: Vec<_> = (0..13)
                .filter(|d| {
                    let s = self.blocks[*d][k];
                    s.n >= 944 && s.weight > 0. && s.sum.iter().all(|v| *v > 0.)
                })
                .collect();
            if usable.len() < 2 {
                continue;
            }
            let best = usable
                .iter()
                .map(|d| self.blocks[*d][k].weight)
                .fold(0., f64::max);
            let mut ref_db = [0.; 2];
            for ch in 0..2 {
                usable.sort_by(|a, b| {
                    let p = |d: usize| self.blocks[d][k].sum[ch] / f64::from(self.blocks[d][k].n);
                    p(*a).total_cmp(&p(*b))
                });
                let wsum: f64 = usable.iter().map(|d| self.blocks[*d][k].weight).sum();
                let mut w = 0.;
                for &d in &usable {
                    let s = self.blocks[d][k];
                    w += s.weight;
                    if w >= wsum * 0.5 {
                        ref_db[ch] = 10. * (s.sum[ch] / f64::from(s.n)).log10();
                        break;
                    }
                }
            }
            for &d in &usable {
                let s = self.blocks[d][k];
                let other = usable
                    .iter()
                    .filter(|q| **q != d)
                    .map(|q| self.blocks[*q][k].weight)
                    .fold(0., f64::max);
                let confidence = (other / best).min(1.);
                obs[d][k] = Offset {
                    db: std::array::from_fn(|ch| {
                        ref_db[ch] - 10. * (s.sum[ch] / f64::from(s.n)).log10()
                    }),
                    w: confidence,
                };
            }
        }
        let fit = |d: usize, x: usize, y: usize, hold: bool| {
            let mut a = Vec::new();
            for j in y.saturating_sub(5)..=(y + 5).min(SIDE - 1) {
                for i in x.saturating_sub(5)..=(x + 5).min(SIDE - 1) {
                    let o = obs[d][j * SIDE + i];
                    if o.w <= 0. || hold && (i / 2 + 2 * (j / 2)) % 5 == (x / 2 + 2 * (y / 2)) % 5 {
                        continue;
                    }
                    let r = (x.abs_diff(i).pow(2) + y.abs_diff(j).pow(2)) as f64;
                    let w = o.w * (-r / 6.).exp();
                    a.push((o.db, w));
                }
            }
            let mut mean = [0.; 2];
            for _ in 0..4 {
                for ch in 0..2 {
                    let mut sw = 0.;
                    let mut sum = 0.;
                    for (v, w) in &a {
                        let b = w * (1.75 / (v[ch] - mean[ch]).abs().max(1.75));
                        sw += b;
                        sum += b * v[ch];
                    }
                    mean[ch] = sum / (sw + 0.12);
                }
            }
            mean
        };
        let mut coeff = vec![vec![[0f32; 2]; SIDE * SIDE]; 13];
        for d in 0..13 {
            for k in 0..SIDE * SIDE {
                let (x, y) = (k % SIDE, k / SIDE);
                let f = fit(d, x, y, false);
                coeff[d][k] = f.map(|v| v as f32);
                if obs[d][k].w >= 0.1 {
                    let pred = fit(d, x, y, true);
                    test.extend([
                        d as f64,
                        x as f64,
                        y as f64,
                        obs[d][k].db[0],
                        pred[0],
                        obs[d][k].db[1],
                        pred[1],
                    ]);
                }
            }
        }
        (Transfer { coeff }, test)
    }
}
impl Transfer {
    pub fn save(&self, h: &hdf5::File, test: &[f64]) -> Result<()> {
        let a: Vec<f32> = self.coeff.iter().flatten().flatten().copied().collect();
        h.new_dataset::<f32>()
            .shape((13, SIDE, SIDE, 2))
            .chunk((1, 32, 32, 2))
            .deflate(2)
            .create("dwell_relative_gain_db")?
            .write_raw(&a)?;
        h.new_dataset::<f64>()
            .shape((test.len() / 7, 7))
            .create("heldout_dwell_xy_measured_predicted_oc_sc_db")?
            .write_raw(test)?;
        Ok(())
    }
    pub fn load(h: &hdf5::File) -> Result<Self> {
        let d = h.dataset("dwell_relative_gain_db")?;
        ensure!(d.shape() == [13, SIDE, SIDE, 2]);
        let a = d.read_raw::<f32>()?;
        Ok(Self {
            coeff: a
                .chunks_exact(SIDE * SIDE * 2)
                .map(|s| s.chunks_exact(2).map(|r| [r[0], r[1]]).collect())
                .collect(),
        })
    }
    pub fn apply(&self, d: usize, k: usize, p: [f64; 2]) -> [f64; 2] {
        let a = &self.coeff[d];
        let u = (((k % N) as f64 + 0.5) / STEP as f64 - 0.5).clamp(0., SIDE as f64 - 1.);
        let v = (((k / N) as f64 + 0.5) / STEP as f64 - 0.5).clamp(0., SIDE as f64 - 1.);
        std::array::from_fn(|ch| {
            let mut db = 0.;
            for (y, b) in [
                (v.floor() as usize, 1. - v.fract()),
                (v.ceil() as usize, v.fract()),
            ] {
                for (x, c) in [
                    (u.floor() as usize, 1. - u.fract()),
                    (u.ceil() as usize, u.fract()),
                ] {
                    db += b * c * f64::from(a[y * SIDE + x][ch]);
                }
            }
            p[ch] * 10f64.powf(db / 10.)
        })
    }
}
/// Chamfer distance to unmeasured paired data. Continuous support weights avoid
/// introducing a step wherever one dwell's finite footprint stops.
pub fn edge_distance(m: &Raster) -> Vec<u8> {
    let w = m.w;
    let h = m.p[0].len() / w;
    let mut e: Vec<_> = (0..w * h)
        .map(|k| {
            if k % w == 0 || k % w == w - 1 || k / w == 0 || k / w == h - 1 {
                1
            } else if m.p.iter().all(|p| p[k].is_finite()) {
                32
            } else {
                0
            }
        })
        .collect();
    for j in 1..h {
        for i in 1..w {
            let k = j * w + i;
            e[k] = e[k].min(1 + e[k - 1].min(e[k - w]));
        }
    }
    for j in (0..h - 1).rev() {
        for i in (0..w - 1).rev() {
            let k = j * w + i;
            e[k] = e[k].min(1 + e[k + 1].min(e[k + w]));
        }
    }
    e
}
pub fn taper(distance: u8) -> f64 {
    let x = (f64::from(distance) + 0.5).min(32.) / 32.;
    x * x * (3. - 2. * x)
}
