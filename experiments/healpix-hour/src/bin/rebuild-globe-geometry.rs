use anyhow::Result;
use lunar_sar::{cheby::*, *};
use std::path::Path;
type V = [f64; 3];
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mul(a: V, b: f64) -> V {
    a.map(|x| x * b)
}
fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
#[derive(Clone)]
pub struct Frame {
    pub data: [f64; 36],
}
fn dot(a: V, b: V) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
impl Frame {
    fn v(&self, k: usize) -> V {
        self.data[k..k + 3].try_into().unwrap()
    }
    fn rotate(&self, x: V, delta: f64) -> V {
        let mut y = [0.; 3];
        for i in 0..3 {
            for j in 0..3 {
                y[i] += (self.data[12 + i * 3 + j] + self.data[21 + i * 3 + j] * delta) * x[j];
            }
        }
        y
    }
    pub fn delay(&self, x: V) -> f64 {
        let mut q = 0.02;
        let mut tau = 2.38;
        for _ in 0..4 {
            let rx = add(self.v(0), mul(self.v(3), q));
            let mut down = tau / 2.;
            let mut target = [0.; 3];
            for _ in 0..5 {
                let delta = q + 1.2 - down;
                target = add(add(self.v(6), mul(self.v(9), delta)), self.rotate(x, delta));
                down = norm(sub(rx, target)) / crate::LIGHT;
            }
            let mut up = down;
            for _ in 0..5 {
                let delta = q + 2.4 - down - up;
                let tx = add(self.v(30), mul(self.v(33), delta));
                up = norm(sub(tx, target)) / crate::LIGHT;
            }
            tau = down + up;
            q = tau.rem_euclid(0.062);
        }
        tau
    }
    pub fn view(&self) -> V {
        let v = sub(self.v(0), self.v(6));
        let mut body = [0.; 3];
        for j in 0..3 {
            for i in 0..3 {
                body[j] += self.data[12 + i * 3 + j] * v[i];
            }
        }
        body
    }
    pub fn incidence_cos(&self, x: V) -> f64 {
        let v = self.view();
        let r = sub(v, x);
        dot(x, r) / (norm(x) * norm(r))
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    let h = hdf5::File::open(dir.join("frames.h5"))?;
    let frames: Vec<Frame> = read_vec(&h, "frames")?
        .chunks_exact(36)
        .map(|x| Frame {
            data: x.try_into().unwrap(),
        })
        .collect();
    let seed = hdf5::File::open(dir.join("seed.h5"))?;
    let lat = read_vec(&seed, "latitude_deg")?;
    let lon = read_vec(&seed, "longitude_east_deg")?;
    let centre: Vec<_> = frames.iter().map(|f| f.delay([0.; 3])).collect();
    let cc = fit(&centre);
    let mut pc = vec![];
    let mut xyz = vec![];
    let mut inc = vec![];
    let fm = Frame {
        data: read_vec(&h, "mid_frame")?.try_into().unwrap(),
    };
    for (&b, &l) in lat.iter().zip(&lon) {
        let (b, l) = (b.to_radians(), l.to_radians());
        let v = mul([b.cos() * l.cos(), b.cos() * l.sin(), b.sin()], 1737.4);
        xyz.extend(v);
        inc.push(fm.incidence_cos(v).acos().to_degrees());
        pc.extend(fit(&frames
            .iter()
            .zip(&centre)
            .map(|(f, c)| f.delay(v) - c)
            .collect::<Vec<_>>()));
    }
    let out = hdf5::File::create(dir.join("geometry-rebuilt.h5"))?;
    for name in [
        "latitude_deg",
        "longitude_east_deg",
        "healpix_order",
        "utc_extent_s",
        "mid_view_unit",
    ] {
        save_vec(&out, name, &read_vec(&seed, name)?)?;
    }
    for (k, v) in [
        ("point_delay_coefficients", pc),
        ("centre_delay_coefficients", cc),
        ("surface_xyz_km", xyz),
        ("incidence_deg", inc),
    ] {
        save_vec(&out, k, &v)?;
    }
    let ids = seed.dataset("nested_index")?.read_raw::<u64>()?;
    out.new_dataset::<u64>()
        .shape(ids.len())
        .create("nested_index")?
        .write_raw(&ids)?;
    println!("Rebuilt {} surface delay histories", ids.len());
    Ok(())
}
