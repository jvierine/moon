use anyhow::Result;
use lunar_sar::{spice::*, LIGHT};
const TX_LAT: f64 = 18.3492;
const TX_LON: f64 = 109.6222;

fn dot(a: V, b: V) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: V) -> V {
    mul(a, norm(a).recip())
}

pub struct Transmit {
    frames: Vec<(V, [V; 3])>,
    steering: f64,
    east: V,
    north: V,
    up: V,
    width_e: f64,
    width_n: f64,
}
impl Transmit {
    pub fn new(spice: &Spice, carrier_hz: f64, time: &[f64]) -> Result<Self> {
        let steering = 440e6 / carrier_hz;
        let (slat, clat) = TX_LAT.to_radians().sin_cos();
        let (slon, clon) = TX_LON.to_radians().sin_cos();
        let east = [-slon, clon, 0.];
        let north = [-slat * clon, -slat * slon, clat];
        let up = [clat * clon, clat * slon, slat];
        let width_e = 1.07_f64.to_radians();
        let width_n = 1.46_f64.to_radians();
        let steps = ((time[1] - time[0]) / 60.).ceil() as usize;
        let mut frames = Vec::with_capacity(steps);
        for i in 0..steps {
            let et = spice.et(time[0] + (i as f64 + 0.5) * (time[1] - time[0]) / steps as f64)?;
            let tx = spice.site(et)?;
            let mut bounce = et + 1.3;
            for _ in 0..4 {
                bounce = et + norm(sub(spice.position("MOON", bounce)?, tx)) / LIGHT;
            }
            let origin = spice.rotate(
                "J2000",
                "ITRF93",
                et,
                sub(spice.position("MOON", bounce)?, tx),
            )?;
            let mut axes = [[0.; 3]; 3];
            for i in 0..3 {
                let mut basis = [0.; 3];
                basis[i] = 1.;
                axes[i] = spice.rotate(
                    "J2000",
                    "ITRF93",
                    et,
                    spice.rotate("MOON_ME", "J2000", bounce, basis)?,
                )?;
            }
            frames.push((origin, axes));
        }
        Ok(Self {
            frames,
            steering,
            east,
            north,
            up,
            width_e,
            width_n,
        })
    }
    pub fn gain(&self, point: V) -> f64 {
        self.frames
            .iter()
            .map(|(origin, axes)| {
                let offset = add(
                    add(mul(axes[0], point[0]), mul(axes[1], point[1])),
                    mul(axes[2], point[2]),
                );
                let target = unit(add(*origin, offset));
                let bore = unit(*origin);
                let du =
                    (dot(target, self.east) - self.steering * dot(bore, self.east)) / self.width_e;
                let dv = (dot(target, self.north) - self.steering * dot(bore, self.north))
                    / self.width_n;
                dot(target, self.up).max(0.).powf(1.37)
                    * (-4. * 2_f64.ln() * (du * du + dv * dv)).exp()
            })
            .sum::<f64>()
            / self.frames.len() as f64
    }
}
