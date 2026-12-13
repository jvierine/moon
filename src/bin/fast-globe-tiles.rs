//! Encode calibrated OC, SC and OC/SC from a registered equal-area mosaic.
//! Tile parents integrate signed linear powers on their common measured area.
#[path = "fast_support/ratio.rs"]
mod ratio;
use anyhow::{ensure, Context, Result};
use lunar_sar::read_vec;
use serde_json::json;
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};
const T: usize = 180;
const NAMES: [&str; 3] = ["fast-oc", "fast-sc", "fast-oc-sc"];
#[derive(Clone, Copy, Default)]
struct Pixel {
    oc: f64,
    sc: f64,
    area: f64,
}
impl Pixel {
    fn add(&mut self, p: Self) {
        self.oc += p.oc;
        self.sc += p.sc;
        self.area += p.area;
    }
    fn db(self, k: usize) -> Option<f64> {
        if self.area <= 0. {
            return None;
        }
        let p = match k {
            0 => self.oc / self.area,
            1 => self.sc / self.area,
            _ if self.oc > 0. && self.sc > 0. => self.oc / self.sc,
            _ => return None,
        };
        (p > 0.).then(|| 10. * p.log10())
    }
}
struct Map {
    oc: Vec<f32>,
    sc: Vec<f32>,
    w: usize,
    h: usize,
    pixel: f64,
    x0: f64,
    y0: f64,
    lon: f64,
    s: f64,
    c: f64,
}
impl Map {
    fn open(p: &Path) -> Result<Self> {
        let h = hdf5::File::open(p)?;
        let oc = h.dataset("oc_sigma0")?;
        let sc = h.dataset("sc_sigma0")?;
        let shape = oc.shape();
        ensure!(shape.len() == 2 && sc.shape() == shape);
        let c = read_vec(&h, "centre_lon_lat_deg")?;
        ensure!(c.len() == 2);
        let get = |k: &str| -> Result<f64> {
            let v = read_vec(&h, k)?;
            ensure!(v.len() == 1 && v[0].is_finite());
            Ok(v[0])
        };
        let pixel = get("pixel_km")?;
        ensure!(pixel > 0.);
        Ok(Self {
            oc: oc.read_raw()?,
            sc: sc.read_raw()?,
            w: shape[1],
            h: shape[0],
            pixel,
            x0: get("x0_km")?,
            y0: get("y0_km")?,
            lon: c[0].to_radians(),
            s: c[1].to_radians().sin(),
            c: c[1].to_radians().cos(),
        })
    }
    // A spherical cap bounds all four corners of a Lambert equal-area rectangle.
    fn intersects_tile(&self, z: usize, x: usize, y: usize) -> bool {
        let span = std::f64::consts::PI / (1usize << z) as f64;
        let lat = std::f64::consts::FRAC_PI_2 - (y as f64 + 0.5) * span;
        let lon = -std::f64::consts::PI + (x as f64 + 0.5) * span;
        let cx = self
            .x0
            .abs()
            .max((self.x0 + self.w as f64 * self.pixel).abs());
        let cy = self
            .y0
            .abs()
            .max((self.y0 + self.h as f64 * self.pixel).abs());
        let max_angle = 2. * (cx.hypot(cy) / (2. * 1737.4)).min(1.).asin();
        let (s, c) = lat.sin_cos();
        let d = (s * self.s + c * self.c * (lon - self.lon).cos())
            .clamp(-1., 1.)
            .acos();
        d <= max_angle + span + 1e-10
    }
    fn at(&self, s: f64, c: f64, lon: f64) -> Option<(Pixel, f64)> {
        let (sd, cd) = (lon - self.lon).sin_cos();
        let dot = self.s * s + self.c * c * cd;
        if dot <= -1. + 1e-14 {
            return None;
        }
        let k = 1737.4 * (2. / (1. + dot)).sqrt();
        let x = ((k * c * sd - self.x0) / self.pixel).floor();
        let y = ((k * (self.c * s - self.s * c * cd) - self.y0) / self.pixel).floor();
        if x < 0. || y < 0. || x >= self.w as f64 || y >= self.h as f64 {
            return None;
        }
        let i = y as usize * self.w + x as usize;
        let (oc, sc) = (self.oc[i] as f64, self.sc[i] as f64);
        if oc.is_finite() && sc.is_finite() {
            let edge = (x + 0.5)
                .min(y + 0.5)
                .min(self.w as f64 - x - 0.5)
                .min(self.h as f64 - y - 0.5)
                * self.pixel;
            let t = (edge / 8.).clamp(0., 1.);
            Some((
                Pixel {
                    oc: oc * c,
                    sc: sc * c,
                    area: c,
                },
                t * t * (3. - 2. * t),
            ))
        } else {
            None
        }
    }
}
fn ratio_only() -> bool {
    std::env::var_os("FAST_RATIO_ONLY").is_some()
}
struct Pyramid {
    maps: Vec<Map>,
    out: PathBuf,
    depth: usize,
    packed: bool,
    range: [[f64; 2]; 3],
    index: [BTreeMap<usize, Vec<String>>; 3],
}
impl Pyramid {
    fn tile(&mut self, z: usize, x: usize, y: usize) -> Result<Vec<Pixel>> {
        let mut pix = vec![Pixel::default(); T * T];
        if !self.maps.iter().any(|m| m.intersects_tile(z, x, y)) {
            return Ok(pix);
        }
        let step_km = 1737.4 * std::f64::consts::PI / (T << z) as f64;
        if z == self.depth
            || self
                .maps
                .iter()
                .filter(|m| m.intersects_tile(z, x, y))
                .all(|m| step_km <= m.pixel)
        {
            let candidates: Vec<_> = self
                .maps
                .iter()
                .filter(|m| m.intersects_tile(z, x, y))
                .collect();
            let step = std::f64::consts::PI / (T << z) as f64;
            for j in 0..T {
                let (s, c) = (std::f64::consts::FRAC_PI_2 - (y * T + j) as f64 * step - 0.5 * step)
                    .sin_cos();
                for i in 0..T {
                    let longitude = -std::f64::consts::PI + ((x * T + i) as f64 + 0.5) * step;
                    let mut samples = candidates.iter().filter_map(|m| m.at(s, c, longitude));
                    if let Some((mut fine, weight)) = samples.next() {
                        if weight < 1. {
                            if let Some((coarse, _)) = samples.next() {
                                fine.oc = weight * fine.oc + (1. - weight) * coarse.oc;
                                fine.sc = weight * fine.sc + (1. - weight) * coarse.sc;
                            }
                        }
                        pix[j * T + i] = fine;
                    }
                }
            }
        } else {
            for dy in 0..2 {
                for dx in 0..2 {
                    let child = self.tile(z + 1, x * 2 + dx, y * 2 + dy)?;
                    for j in 0..T {
                        for i in 0..T {
                            pix[((dy * T + j) / 2) * T + (dx * T + i) / 2].add(child[j * T + i]);
                        }
                    }
                }
            }
            for p in &mut pix {
                p.oc *= 0.25;
                p.sc *= 0.25;
                p.area *= 0.25;
            }
        }
        for (k, name) in NAMES
            .iter()
            .enumerate()
            .skip(if ratio_only() { 2 } else { 0 })
        {
            let [lo, hi] = self.range[k];
            let bytes: Vec<_> = pix
                .iter()
                .map(|p| {
                    p.db(k).map_or(0, |v| {
                        1 + (254. * ((v - lo) / (hi - lo)).clamp(0., 1.)).round() as u8
                    })
                })
                .collect();
            if bytes.iter().any(|v| *v != 0) {
                let root = self.out.join(name);
                let dir = if self.packed {
                    root.clone()
                } else {
                    root.join(z.to_string())
                };
                std::fs::create_dir_all(&dir)?;
                let key = format!("{x}_{y}");
                if self.packed {
                    use std::io::Write;
                    let mut f = std::fs::OpenOptions::new()
                        .append(true)
                        .create(true)
                        .open(dir.join(format!("level-{z}.pack")))?;
                    f.write_all(&bytes)?;
                } else {
                    std::fs::write(dir.join(format!("{key}.bin")), bytes)?;
                }
                self.index[k].entry(z).or_default().push(key);
            }
        }
        Ok(pix)
    }
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let packed = a.len() == 11 && a[10] == "--packed";
    ensure!(a.len()==10 || packed,"usage: fast-globe-tiles MAP_H5 NEW_DIRECTORY LEVEL OC_MIN OC_MAX SC_MIN SC_MAX OC_SC_MIN OC_SC_MAX (limits in dB)");
    let out = PathBuf::from(&a[2]);
    let path = Path::new(&a[1]);
    let mut sources = if path.is_dir() {
        std::fs::read_dir(path)?
            .map(|e| e.map(|e| e.path()))
            .collect::<std::io::Result<Vec<_>>>()?
    } else {
        vec![path.to_owned()]
    };
    sources.retain(|p| p.extension().is_some_and(|s| s == "h5"));
    sources.sort();
    let mut maps = sources
        .iter()
        .map(|p| Map::open(p))
        .collect::<Result<Vec<_>>>()?;
    // Keep the direct OC and SC exports intact. In ratio mode only export
    // the ratio pyramid, with pairs filtered before projection and reduction.
    if std::env::var_os("FAST_RATIO_ONLY").is_some() {
        for m in &mut maps {
            (m.oc, m.sc) = (0..m.oc.len())
                .map(|i| ratio::pair(&m.oc, &m.sc, m.w, i))
                .unzip();
        }
    }
    ensure!(!maps.is_empty(), "no calibrated mosaics");
    maps.sort_by(|a, b| a.pixel.total_cmp(&b.pixel));
    let pixel = maps[0].pixel;
    let coarsest = maps.last().unwrap().pixel;
    let depth = a[3].parse::<usize>()?;
    ensure!(depth <= 8);
    let mut range = [[0.; 2]; 3];
    for (i, r) in range.iter_mut().enumerate() {
        *r = [a[4 + 2 * i].parse::<f64>()?, a[5 + 2 * i].parse::<f64>()?];
        ensure!(r.iter().all(|x| x.is_finite()) && r[0] < r[1]);
    }
    std::fs::create_dir(&out).context("output directory must be new")?;
    let mut p = Pyramid {
        packed,
        maps,
        out,
        depth,
        range,
        index: Default::default(),
    };
    for x in 0..2 {
        p.tile(0, x, 0)?;
    }
    for (k, name) in NAMES
        .iter()
        .enumerate()
        .skip(if ratio_only() { 2 } else { 0 })
    {
        ensure!(!p.index[k].is_empty(), "no measured pixels in {name}");
        let dir = p.out.join(name);
        let limits = p.range[k];
        let meta = json!({"tile":T,"max_level":depth,"db_lo":limits[0],"db_hi":limits[1],"display_lo":limits[0],"display_hi":limits[1],"unit":"dB","quantity":(["OC sigma0 (m2/m2)","SC sigma0 (m2/m2)","OC/SC power ratio"][k]),"pixel_km":pixel,"coarsest_grid_km":coarsest,"packed_level_files":u8::from(packed),"encoding":"0 missing, 1 through 255 logarithmic, absolute dB. Coarse pixels integrate signed linear powers over common lunar surface area before taking ratios."});
        std::fs::write(dir.join("meta.json"), serde_json::to_vec(&meta)?)?;
        std::fs::write(dir.join("index.json"), serde_json::to_vec(&p.index[k])?)?;
    }
    Ok(())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn aggregate_signed_power_before_ratio() {
        let mut a = Pixel {
            oc: -1.,
            sc: 1.,
            area: 1.,
        };
        a.add(Pixel {
            oc: 9.,
            sc: 3.,
            area: 1.,
        });
        assert!((a.db(2).unwrap() - 10. * 2_f64.log10()).abs() < 1e-12);
        assert!(Pixel::default().db(2).is_none());
    }
}
