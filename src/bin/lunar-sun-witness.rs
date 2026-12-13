//! Search for a direct ray from a recorded ephemeris Sun position to each surviving lower-latitude DEM vertex.
use anyhow::{ensure, Result};
use lunar_sar::{
    spice::{add, mul, norm, sub, Spice, V},
    text,
};
use std::{env, fs, path::Path};
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
const NX: usize = 23040;
const NY: usize = 11520;
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V) -> V {
    mul(a, 1. / norm(a))
}
struct Mesh {
    dem: Vec<i16>,
    lat: Vec<(f64, f64)>,
    lon: Vec<(f64, f64)>,
    max: f64,
}
impl Mesh {
    fn point(&self, i: isize, j: usize) -> V {
        let x = i.rem_euclid(NX as isize) as usize;
        let (s, c) = self.lat[j];
        let (u, v) = self.lon[x];
        let r = 1737.4 + 0.0005 * f64::from(self.dem[j * NX + x]);
        [r * c * v, r * c * u, r * s]
    }
    fn clear(&self, p: V, ray: V) -> bool {
        // Past this distance the outgoing ray is above the highest vertex on the Moon.
        let r = norm(p);
        let b = dot(p, ray);
        let end = (b * b + (self.max - r) * (self.max + r)).sqrt() - b + 0.01;
        // The ray remains within 78 degrees latitude for
        // these tests. In 100 m its projected path crosses at most about one grid spacing in
        // either coordinate. Adjacent cells cover triangles touching a row or column edge.
        let mut t = 0.;
        let mut previous = (isize::MIN, 0isize);
        while t <= end + 0.1 {
            let q = add(p, mul(ray, t));
            let lat = (q[2] / norm(q)).asin().to_degrees();
            assert!(lat.abs() < 78.);
            let x = (q[1].atan2(q[0]).to_degrees() * 64. - 0.5).floor() as isize;
            let y = ((90. - lat) * 64. - 0.5).floor() as isize;
            if previous != (x, y) {
                for j in y - 1..=y + 1 {
                    for i in x - 1..=x + 1 {
                        let a = sub(self.point(i, j as usize), p);
                        let b = sub(self.point(i + 1, j as usize), p);
                        let c = sub(self.point(i, (j + 1) as usize), p);
                        let d = sub(self.point(i + 1, (j + 1) as usize), p);
                        if hit(ray, a, b, c) || hit(ray, c, b, d) {
                            return false;
                        }
                    }
                }
                previous = (x, y);
            }
            t += 0.1;
        }
        true
    }
}
fn hit(ray: V, a: V, b: V, c: V) -> bool {
    let e = sub(b, a);
    let f = sub(c, a);
    let h = cross(ray, f);
    let det = dot(e, h);
    if det.abs() < 1e-14 {
        return false;
    }
    let v = mul(a, -1.);
    let u = dot(v, h) / det;
    let q = cross(v, e);
    let w = dot(ray, q) / det;
    u >= -1e-9 && w >= -1e-9 && u + w <= 1. + 1e-9 && dot(f, q) / det > 1e-7
}
fn main() -> Result<()> {
    let a: Vec<_> = env::args().collect();
    ensure!(
        (6..=7).contains(&a.len()),
        "lunar-sun-witness LDEM64 NOON_H5 KERNELS CSPICE_LIB OUTPUT_H5 [PRIOR_WITNESS_H5]"
    );
    let bytes = fs::read(&a[1])?;
    ensure!(bytes.len() == 2 * NX * NY);
    let dem: Vec<_> = bytes
        .chunks_exact(2)
        .map(|b| i16::from_le_bytes([b[0], b[1]]))
        .collect();
    drop(bytes);
    let max = 1737.4 + 0.0005 * f64::from(*dem.iter().max().unwrap());
    let mesh = Mesh {
        dem,
        max,
        lat: (0..NY)
            .map(|i| (90. - (i as f64 + 0.5) / 64.).to_radians().sin_cos())
            .collect(),
        lon: (0..NX)
            .map(|i| ((i as f64 + 0.5) / 64.).to_radians().sin_cos())
            .collect(),
    };
    let ds = hdf5::File::open(&a[2])?.dataset("local_noon_unresolved")?;
    ensure!(ds.shape() == [NY, NX]);
    let mask = ds.read_raw::<u8>()?;
    let spice = Spice::new(&a[4], Path::new(&a[3]), "de440s.bsp")?;
    let mut suns = Vec::new();
    let refine = a.get(6).is_some();
    let first = if refine { 946684800.0 } else { 1640995200.0 };
    let steps = if refine { 20 * 366 * 4 } else { 366 * 2 };
    // Keep actual epochs at the two extremes in each subsolar longitude interval.
    let mut extremes = vec![
        [
            (f64::INFINITY, 0., [0.; 3]),
            (f64::NEG_INFINITY, 0., [0.; 3])
        ];
        1440
    ];
    for i in 0..steps {
        let utc = first + if refine { 21600. } else { 43200. } * i as f64;
        let et = spice.et(utc)?;
        let dir = spice.rotate(
            "J2000",
            "MOON_ME",
            et,
            sub(spice.position("SUN", et)?, spice.position("MOON", et)?),
        )?;
        if refine {
            let x = (dir[1].atan2(dir[0]).to_degrees().rem_euclid(360.) * 4.) as usize;
            let lat = dir[2] / norm(dir);
            if lat < extremes[x][0].0 {
                extremes[x][0] = (lat, utc, dir)
            }
            if lat > extremes[x][1].0 {
                extremes[x][1] = (lat, utc, dir)
            }
        } else {
            suns.push((utc, dir));
        }
    }
    if refine {
        for bin in extremes {
            ensure!(bin[0].1 > 0.);
            for (_, utc, dir) in bin {
                suns.push((utc, dir));
            }
        }
    }
    let mut prior = std::collections::HashMap::new();
    if let Some(path) = a.get(6) {
        let h = hdf5::File::open(path)?;
        for r in h
            .dataset("longitude_latitude_sunlit_utc_s")?
            .read_raw::<f64>()?
            .chunks_exact(3)
        {
            if r[2].is_finite() {
                let i = ((90. - r[1]) * 64.).floor() as usize * NX + (r[0] * 64.).floor() as usize;
                prior.insert(i, r[2]);
            }
        }
    }
    let mut rows = Vec::new();
    let mut n = [0usize; 3];
    let mut unresolved = [0usize; 3];
    for (i, &flag) in mask.iter().enumerate() {
        if flag == 0 {
            continue;
        }
        let j = i / NX;
        let lat = 90. - (j as f64 + 0.5) / 64.;
        if lat.abs() >= 65. {
            continue;
        }
        let x = i % NX;
        let lon = (x as f64 + 0.5) / 64.;
        let p = mesh.point(x as isize, j);
        let up = unit(p);
        let east = unit(cross([0., 0., 1.], up));
        let north = cross(up, east);
        let z = usize::from(lat.abs() >= 45.) + usize::from(lat.abs() >= 58.);
        n[z] += 1;
        if let Some(&utc) = prior.get(&i) {
            rows.extend([lon, lat, utc]);
            continue;
        }
        let sectors = if refine { 720 } else { 24 };
        let mut best = vec![(0., 0., [0.; 3]); sectors];
        for &(utc, sun) in &suns {
            let dir = unit(sub(sun, p));
            let elev = dot(up, dir);
            if elev < if refine { 0.01745 } else { 0.26 } {
                continue;
            }
            let sector = (dot(dir, east)
                .atan2(dot(dir, north))
                .to_degrees()
                .rem_euclid(360.)
                * (sectors as f64 / 360.)) as usize;
            if elev > best[sector].0 {
                best[sector] = (elev, utc, dir)
            }
        }
        best.sort_by(|a, b| b.0.total_cmp(&a.0));
        let witness = best
            .iter()
            .find(|(el, _, dir)| *el > 0. && mesh.clear(p, *dir));
        if witness.is_none() {
            unresolved[z] += 1
        }
        rows.extend([lon, lat, witness.map_or(f64::NAN, |v| v.1)]);
    }
    let f = hdf5::File::create_excl(&a[5])?;
    f.new_dataset::<f64>()
        .shape((rows.len() / 3, 3))
        .create("longitude_latitude_sunlit_utc_s")?
        .write_raw(&rows)?;
    text(&f,"method","One clear ray to the solar centre disproves permanent shadow at the given epoch. Topocentric solar positions from DE440 in MOON_ME, local triangular mesh of LDEM_64, rays traced beyond maximum global terrain height. Missing witnesses are unresolved, not detections.")?;
    println!("lower latitude bands 0..45, 45..58, 58..65: {n:?} tested; {unresolved:?} unresolved");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn direct_sun_ray_hits_only_forward_facing_terrain() {
        let a = [-1., -1., 2.];
        let b = [1., -1., 2.];
        let c = [0., 1., 2.];
        assert!(hit([0., 0., 1.], a, b, c));
        assert!(!hit([0., 0., -1.], a, b, c));
        assert!(!hit(unit([3., 0., 1.]), a, b, c));
    }
}
