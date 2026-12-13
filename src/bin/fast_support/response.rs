//! Smooth radiometric transfer in observing coordinates. The evaluation uses no
//! reference footprints, reference pixel counts or lunar tile indices.
use super::surface::*;
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use std::path::Path;
const DIM: usize = 7;
pub type Terms = [f64; DIM];

pub struct Geometry {
    core: Terms,
    normal: V,
    view: V,
    axes: [V; 2],
    pointings: Vec<V>,
}

fn unit(v: V) -> V {
    v.map(|x| x / dot(v, v).sqrt())
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Geometry {
    pub fn load(model: &hdf5::File, root: &Path) -> Result<Self> {
        let st = hdf5::File::open(root.join("root-20221018/sector-states.h5"))?;
        let mut v = views(&st)?;
        v.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut normals = Vec::new();
        let mut dirs = Vec::new();
        for l in std::fs::read_to_string(root.join("centres/20221018-one/windows.txt"))?.lines() {
            let fields: Vec<_> = l.split_whitespace().collect();
            ensure!(fields.len() >= 3);
            let a: f64 = fields[1].parse()?;
            let b: f64 = fields[2].parse()?;
            let sight: Vec<V> = v
                .iter()
                .filter(|(t, _)| *t >= a && *t <= b)
                .map(|(_, frame)| {
                    let tx = unit(frame.tx);
                    let rx = unit(frame.rx);
                    unit(std::array::from_fn(|i| tx[i] + rx[i]))
                })
                .collect();
            ensure!(sight.len() >= 2);
            normals.push(unit(cross(sight[0], *sight.last().unwrap())));
            dirs.extend(sight);
        }
        let average = |v: &[V]| unit(std::array::from_fn(|i| v.iter().map(|p| p[i]).sum()));
        let axes = read_vec(model, "plane_east_north_moon_me")?;
        let centres = read_vec(model, "boresight_moon_me")?;
        ensure!(normals.len() == 12 && axes.len() == 6 && centres.len() == 3 * normals.len());
        let mut geom = Self {
            core: [0.; DIM],
            normal: average(&normals),
            view: average(&dirs),
            axes: [tripl(&axes), tripl(&axes[3..])],
            pointings: centres.chunks_exact(3).map(tripl).collect(),
        };
        // No reliable azimuthal transfer at low incidence. Continue the
        // mean log gain of the innermost well-sampled annulus, not the
        // singular angular coordinate, into the subradar region.
        let east = unit(cross([0., 0., 1.], geom.view));
        let north = cross(geom.view, east);
        let (s, c) = 28f64.to_radians().sin_cos();
        for k in 0..360 {
            let (v, u) = (k as f64).to_radians().sin_cos();
            let p = std::array::from_fn(|j| c * geom.view[j] + s * (u * east[j] + v * north[j]));
            let features = geom.outer(p, c);
            for (x, y) in geom.core.iter_mut().zip(features) {
                *x += y / 360.;
            }
        }
        Ok(geom)
    }
    pub fn angle(&self, x: f64, y: f64) -> f64 {
        dot(self.view, pos(x, y)).clamp(0., 1.).acos().to_degrees()
    }
    pub fn terms(&self, x: f64, y: f64) -> Terms {
        let p = pos(x, y);
        let mu = dot(self.view, p).clamp(0., 1.);
        let t = ((mu.acos().to_degrees() - 20.) / 16.).clamp(0., 1.);
        if t == 0. {
            return self.core;
        }
        let weight = t * t * (3. - 2. * t);
        let outer = self.outer(p, mu);
        std::array::from_fn(|i| self.core[i] + weight * (outer[i] - self.core[i]))
    }
    fn outer(&self, p: V, mu: f64) -> Terms {
        let projected = dot(self.normal, p);
        let distance = (projected * projected + 0.012).sqrt() / (1.0 - mu * mu).sqrt();
        let mut response = 0.;
        for &bore in &self.pointings {
            let delta = minus(p, bore);
            let radius2 = self
                .axes
                .iter()
                .map(|&axis| (dot(delta, axis) * R / 280.).powi(2))
                .sum::<f64>();
            response += (-0.5 * radius2).exp();
        }
        let loss = -(response + 0.005).ln() / 4.;
        [
            1.,
            mu,
            mu * mu,
            distance,
            distance * distance,
            projected,
            loss,
        ]
    }
}
pub fn predict(coeff: &[Terms; 2], features: Terms) -> [f64; 2] {
    coeff.map(|c| c.into_iter().zip(features).map(|(a, b)| a * b).sum())
}
pub fn fit(samples: &[(Terms, [f64; 2])]) -> Result<[Terms; 2]> {
    ensure!(samples.len() > 100);
    let mut coeff = [[0.; DIM]; 2];
    for _ in 0..10 {
        let mut a = [[0.; DIM + 2]; DIM];
        for i in 1..DIM {
            a[i][i] = 1.;
        }
        for &(features, y) in samples {
            let prev = predict(&coeff, features);
            let err = (y[0] - prev[0]).hypot(y[1] - prev[1]);
            let w = 2. / err.max(2.);
            for i in 0..DIM {
                for j in 0..DIM {
                    a[i][j] += w * features[i] * features[j];
                }
                for ch in 0..2 {
                    a[i][DIM + ch] += w * features[i] * y[ch];
                }
            }
        }
        for i in 0..DIM {
            let diag = a[i][i];
            ensure!(diag > 1e-10);
            for x in &mut a[i] {
                *x /= diag
            }
            let row = a[i];
            for j in 0..DIM {
                if j == i {
                    continue;
                }
                let c = a[j][i];
                for k in i..DIM + 2 {
                    a[j][k] -= c * row[k];
                }
            }
        }
        for ch in 0..2 {
            coeff[ch] = std::array::from_fn(|i| a[i][DIM + ch]);
        }
    }
    Ok(coeff)
}

// Relative to the 18–24 degree reference annulus of fast-specular-closure.
// The taper and its first derivative vanish at the inner edge of the annulus.
pub fn core_weight(angle: f64) -> f64 {
    (1. - (angle / 18.).powi(2)).max(0.).powi(2)
}
pub fn core_fit(file: &Path) -> Result<[f64; 2]> {
    let h = hdf5::File::open(file)?;
    let rows = h
        .dataset("angle_ch_dwells_obs_pred_residual_pass1_pass2_db")?
        .read_raw::<f64>()?;
    ensure!(rows.len() % 8 == 0);
    let mut amplitudes = [0.; 2];
    for ch in 0..2 {
        // Do not constrain the central resolution element with the
        // singular specular geometry. Keep pass 2 for comparison.
        let samples: Vec<_> = rows
            .chunks_exact(8)
            .filter(|r| {
                r[1] == ch as f64 && r[2] == 12. && (3.0..18.).contains(&r[0]) && r[6].is_finite()
            })
            .collect();
        ensure!(samples.len() == 8);
        ensure!(
            samples
                .iter()
                .enumerate()
                .all(|(k, r)| r[0] == (3 + 2 * k) as f64),
            "unexpected profile binning"
        );
        let den = samples
            .iter()
            .map(|r| core_weight(r[0]).powi(2))
            .sum::<f64>();
        amplitudes[ch] = samples
            .iter()
            .map(|r| core_weight(r[0]) * r[6])
            .sum::<f64>()
            / den;
        ensure!(
            amplitudes[ch].abs() < 2.,
            "recheck native profile and common-scale inputs"
        );
    }
    Ok(amplitudes)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn axis_and_joins_are_regular() {
        let geometry = Geometry {
            core: [1., 0.88, 0.77, 0.7, 0.55, 0., 0.],
            normal: [0., 0., 1.],
            view: pos(0., 0.),
            axes: [[0., 1., 0.], [0., 0., 1.]],
            pointings: vec![pos(100., 0.)],
        };
        let at = |angle: f64| geometry.terms(2. * R * (angle.to_radians() / 2.).sin(), 0.);
        assert_eq!(at(0.), geometry.core);
        for theta in [20., 36.] {
            let a = at(theta - 1e-4);
            let b = at(theta);
            let c = at(theta + 1e-4);
            for i in 0..DIM {
                assert!((c[i] - 2. * b[i] + a[i]).abs() < 1e-7);
            }
        }
        assert_eq!(core_weight(0.), 1.);
        assert!(core_weight(17.999) < 1e-7);
        assert_eq!(core_weight(18.), 0.);
        assert_eq!(core_weight(45.), 0.);
    }

    #[test]
    fn robust_fit_preserves_polarization_and_rejects_bright_outliers() {
        let mut truth = [[0.; DIM]; 2];
        truth[0][0] = 1.25;
        truth[1][0] = -0.5;
        truth[0][3] = -2.;
        truth[1][2] = 3.;
        let mut data = vec![];
        for k in 0..1024 {
            let f = std::array::from_fn(|i| {
                if i == 0 || (k & (1 << i)) == 0 {
                    1.
                } else {
                    -1.
                }
            });
            let mut obs = predict(&truth, f);
            if k % 59 == 0 {
                obs[1] += 35.;
            }
            data.push((f, obs));
        }
        let fitted = fit(&data).unwrap();
        for (a, b) in fitted.concat().iter().zip(truth.concat()) {
            assert!((a - b).abs() < 0.05);
        }
    }
}
