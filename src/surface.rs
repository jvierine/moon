//! Cached second-order kinematics for short retarded-time offsets about the lunar centre.
//! All absolute ephemeris calls remain in CSPICE; the approximation is validated against it.
use crate::{spice::*, LIGHT};
use anyhow::{ensure, Result};
#[derive(Clone)]
pub struct SurfacePose {
    pub packed: Vec<f64>,
}
fn v(x: &[f64], i: usize) -> V {
    [x[i], x[i + 1], x[i + 2]]
}
fn matrix(x: &[f64], i: usize, p: V) -> V {
    add(
        add(mul(v(x, i), p[0]), mul(v(x, i + 3), p[1])),
        mul(v(x, i + 6), p[2]),
    )
}
impl SurfacePose {
    pub fn mean_observer_body(&self) -> V {
        let x = mul(add(v(&self.packed, 0), v(&self.packed, 3)), -0.5);
        [
            x.iter().zip(v(&self.packed, 18)).map(|(a, b)| a * b).sum(),
            x.iter().zip(v(&self.packed, 21)).map(|(a, b)| a * b).sum(),
            x.iter().zip(v(&self.packed, 24)).map(|(a, b)| a * b).sum(),
        ]
    }
    pub fn new(s: &Spice, t: f64) -> Result<Self> {
        let rx = s.site(t)?;
        let mut tb = t - 1.2;
        for _ in 0..6 {
            tb = t - norm(sub(s.position("MOON", tb)?, rx)) / LIGHT;
        }
        let m = s.position("MOON", tb)?;
        let mut tt = tb - 1.2;
        for _ in 0..6 {
            tt = tb - norm(sub(m, s.site(tt)?)) / LIGHT;
        }
        let tx = s.site(tt)?;
        let mm = s.position("MOON", tb - 1.)?;
        let mp = s.position("MOON", tb + 1.)?;
        let sm = s.site(tt - 1.)?;
        let sp = s.site(tt + 1.)?;
        let mut packed = vec![];
        for a in [
            sub(m, rx),
            sub(m, tx),
            mul(sub(mp, mm), 0.5),
            sub(add(mp, mm), mul(m, 2.)),
            mul(sub(sp, sm), 0.5),
            sub(add(sp, sm), mul(tx, 2.)),
        ] {
            packed.extend(a);
        }
        for derivative in 0..3 {
            for p in [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]] {
                let z = s.rotate("MOON_ME", "J2000", tb, p)?;
                let lo = s.rotate("MOON_ME", "J2000", tb - 1., p)?;
                let hi = s.rotate("MOON_ME", "J2000", tb + 1., p)?;
                packed.extend(match derivative {
                    0 => z,
                    1 => mul(sub(hi, lo), 0.5),
                    _ => sub(add(hi, lo), mul(z, 2.)),
                });
            }
        }
        ensure!(packed.len() == 45, "pose layout");
        Ok(Self { packed })
    }
    pub fn delay(&self, xyz: V) -> f64 {
        let p = &self.packed;
        let down0 = norm(v(p, 0)) / LIGHT;
        let up0 = norm(v(p, 3)) / LIGHT;
        let mut dt = 0.;
        let mut down = down0;
        let mut offset = [0.; 3];
        let rotated = matrix(p, 18, xyz);
        let rate = add(v(p, 6), matrix(p, 27, xyz));
        let accel = add(v(p, 9), matrix(p, 36, xyz));
        for _ in 0..4 {
            offset = add(rotated, add(mul(rate, dt), mul(accel, 0.5 * dt * dt)));
            down = norm(add(v(p, 0), offset)) / LIGHT;
            dt = down0 - down;
        }
        let mut dtt = dt;
        let mut up = up0;
        for _ in 0..4 {
            let station = add(mul(v(p, 12), dtt), mul(v(p, 15), 0.5 * dtt * dtt));
            up = norm(sub(add(v(p, 3), offset), station)) / LIGHT;
            dtt = dt + up0 - up;
        }
        down + up
    }
}
