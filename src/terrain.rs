//! Immutable, shared, memory-mapped LOLA radial heights: the four LDEM_256 quadrant tiles
//! (256 pixels per degree, about 118 m) when all of them are in the directory, else LDEM_64.
//! Regional LDEM_512/LDEM_1024 tiles (`ldem_<ppd>_<lat0>_<lat1>_<lon0>_<lon1>.img` with label)
//! in the same directory override the global map wherever all four bilinear neighbours lie in
//! tiles of the finest available resolution; adjacent tiles are sampled seamlessly.
use crate::spice::{mul, norm, V};
use anyhow::{ensure, Result};
use memmap2::Mmap;
use std::{fs::File, path::Path};
pub struct Terrain {
    /// One global map (LDEM_64) or the tiles [north 0-180, north 180-360, south 0-180, south 180-360].
    data: Vec<Mmap>,
    ppd: f64,
    pub label: String,
    /// Regional tiles of one finer resolution, empty when none are present.
    regional: Vec<Region>,
    regional_ppd: f64,
}
/// One regional tile: global pixel row/column of its first sample and its size.
struct Region {
    data: Mmap,
    row0: i64,
    col0: i64,
    rows: i64,
    cols: i64,
}
fn label_number(label: &str, key: &str) -> Result<f64> {
    let line = label
        .lines()
        .find(|l| l.trim_start().starts_with(key) && l.trim_start()[key.len()..].trim_start().starts_with('='))
        .ok_or_else(|| anyhow::anyhow!("terrain label lacks {key}"))?;
    let v = line.split('=').nth(1).unwrap().split_whitespace().next().unwrap_or("");
    Ok(v.trim_end_matches('.').parse::<f64>().or_else(|_| v.parse::<f64>())?)
}
/// Regional tiles in `dir` at the finest resolution present, with their labels validated.
fn open_regional(dir: &Path, min_ppd: f64) -> Result<(Vec<Region>, f64, String)> {
    let mut found: Vec<(f64, std::path::PathBuf)> = vec![];
    for e in std::fs::read_dir(dir)? {
        let p = e?.path();
        let n = p.file_name().and_then(|n| n.to_str()).unwrap_or("").to_string();
        let parts: Vec<&str> = n.trim_end_matches(".img").split('_').collect();
        if n.ends_with(".img") && parts.len() == 6 && parts[0] == "ldem" {
            if let Ok(ppd) = parts[1].parse::<f64>() {
                if ppd > min_ppd {
                    found.push((ppd, p));
                }
            }
        }
    }
    let Some(ppd) = found.iter().map(|f| f.0).reduce(f64::max) else { return Ok((vec![], 0., String::new())) };
    let mut regions = vec![];
    let mut names = vec![];
    for (_, img) in found.into_iter().filter(|f| f.0 == ppd) {
        let label = std::fs::read_to_string(img.with_extension("lbl"))?;
        for required in ["LSB_INTEGER", "SCALING_FACTOR        = 0.5", "1737400.", "MEAN EARTH/POLAR AXIS OF DE421", "UNIT                  = METER"] {
            ensure!(label.contains(required), "unsupported terrain label {}: missing {required}", img.display());
        }
        ensure!(label_number(&label, "SAMPLE_BITS")? == 16., "terrain sample bits");
        ensure!(label_number(&label, "MAP_RESOLUTION")? == ppd, "terrain resolution does not match {}", img.display());
        let rows = label_number(&label, "LINES")? as i64;
        let cols = label_number(&label, "LINE_SAMPLES")? as i64;
        // Pixel-registered simple cylindrical (PDS): line offset = lat_max*ppd - 0.5 and
        // sample offset = (centre_lon - lon_min)*ppd - 0.5, so the first pixel's edge is at (lat_max, lon_min).
        let line_off = label_number(&label, "LINE_PROJECTION_OFFSET")?;
        let sample_off = label_number(&label, "SAMPLE_PROJECTION_OFFSET")?;
        let lat_max = label_number(&label, "MAXIMUM_LATITUDE")?;
        let lon_min = label_number(&label, "WESTERNMOST_LONGITUDE")?;
        let centre_lon = label_number(&label, "CENTER_LONGITUDE")?;
        ensure!((line_off - (lat_max * ppd - 0.5)).abs() < 1e-6 && (sample_off - ((centre_lon - lon_min) * ppd - 0.5)).abs() < 1e-6, "terrain projection offsets of {}", img.display());
        let file = File::open(&img)?;
        ensure!(file.metadata()?.len() as i64 == rows * cols * 2, "terrain file length of {}", img.display());
        let data = unsafe { Mmap::map(&file)? };
        regions.push(Region { data, row0: ((90. - lat_max) * ppd).round() as i64, col0: (lon_min * ppd).round() as i64, rows, cols });
        names.push(img.file_stem().unwrap().to_string_lossy().into_owned());
    }
    names.sort();
    Ok((regions, ppd, names.join(", ")))
}
const QUADRANTS: [&str; 4] = ["00n_90n_000_180", "00n_90n_180_360", "90s_00s_000_180", "90s_00s_180_360"];
fn sample(data: &[u8], nx: usize, ny: usize, ppd: f64, lat: f64, lon: f64) -> f64 {
    sample_with(nx, ny, ppd, lat, lon, |row, col| {
        let at = (row * nx + col) * 2;
        i16::from_le_bytes([data[at], data[at + 1]])
    })
}
/// Bilinear radius (km) on a global pixel-registered grid of nx x ny, read through `dn(row, col)`.
fn sample_with(nx: usize, ny: usize, ppd: f64, lat: f64, lon: f64, dn: impl Fn(usize, usize) -> i16) -> f64 {
    let x = lon.rem_euclid(360.) * ppd - 0.5;
    let y = ((90. - lat.clamp(-90., 90.)) * ppd - 0.5).clamp(0., ny as f64 - 1.);
    let ix = x.floor() as i64;
    let iy = y.floor() as usize;
    let fx = x - x.floor();
    let fy = y - iy as f64;
    let mut sum = 0.;
    for (dx, wx) in [(0, 1. - fx), (1, fx)] {
        for (dy, wy) in [(0, 1. - fy), (1, fy)] {
            let col = (ix + dx).rem_euclid(nx as i64) as usize;
            let row = (iy + dy).min(ny - 1);
            sum += wx * wy * dn(row, col) as f64;
        }
    }
    1737.4 + sum * 0.0005
}
impl Terrain {
    pub fn open(dir: &Path) -> Result<Self> {
        let tiles: Vec<_> = QUADRANTS.iter().map(|q| dir.join(format!("ldem_256_{q}.img"))).collect();
        if tiles.iter().all(|t| t.metadata().map(|m| m.len() == 2_123_366_400).unwrap_or(false)) {
            let mut label = String::new();
            for q in QUADRANTS {
                let l = std::fs::read_to_string(dir.join(format!("ldem_256_{q}.lbl")))?;
                for required in ["LSB_INTEGER", "23040", "46080", "SCALING_FACTOR        = 0.5", "1737400.", "256 <pixel/deg>", "MEAN EARTH/POLAR AXIS OF DE421"] {
                    ensure!(l.contains(required), "unsupported terrain label ldem_256_{q}: missing {required}");
                }
                label = l;
            }
            let data = tiles.iter().map(|t| Ok(unsafe { Mmap::map(&File::open(t)?)? })).collect::<Result<Vec<_>>>()?;
            let (regional, regional_ppd, names) = open_regional(dir, 256.)?;
            return Ok(Self { data, ppd: 256., label: with_regional(label, &names), regional, regional_ppd });
        }
        let label = std::fs::read_to_string(dir.join("ldem_64.lbl"))?;
        for required in [
            "LDEM_64",
            "LSB_INTEGER",
            "11520",
            "23040",
            "0.5",
            "1737400.",
            "MEAN EARTH/POLAR AXIS OF DE421",
        ] {
            ensure!(
                label.contains(required),
                "unsupported terrain label: missing {required}"
            );
        }
        let file = File::open(dir.join("ldem_64.img"))?;
        ensure!(file.metadata()?.len() == 530841600, "terrain file length");
        // The downloaded product is published by atomic rename and is immutable while mapped.
        let data = unsafe { Mmap::map(&file)? };
        let (regional, regional_ppd, names) = open_regional(dir, 256.)?;
        Ok(Self { data: vec![data], ppd: 64., label: with_regional(label, &names), regional, regional_ppd })
    }
    /// Regional radius (km) when all four bilinear neighbours lie in regional tiles.
    fn regional_radius(&self, lat: f64, lon: f64) -> Option<f64> {
        if self.regional.is_empty() {
            return None;
        }
        let ppd = self.regional_ppd;
        let (nx, ny) = ((360. * ppd) as i64, (180. * ppd) as i64);
        let x = lon.rem_euclid(360.) * ppd - 0.5;
        let y = (90. - lat.clamp(-90., 90.)) * ppd - 0.5;
        let (ix, iy) = (x.floor() as i64, y.floor() as i64);
        let (fx, fy) = (x - ix as f64, y - iy as f64);
        let mut sum = 0.;
        for (dx, wx) in [(0, 1. - fx), (1, fx)] {
            for (dy, wy) in [(0, 1. - fy), (1, fy)] {
                if wx * wy == 0. {
                    continue;
                }
                let col = (ix + dx).rem_euclid(nx);
                let row = iy + dy;
                if row < 0 || row >= ny {
                    return None;
                }
                let t = self.regional.iter().find(|t| row >= t.row0 && row < t.row0 + t.rows && (col - t.col0).rem_euclid(nx) < t.cols)?;
                let at = (((row - t.row0) * t.cols + (col - t.col0).rem_euclid(nx)) * 2) as usize;
                sum += wx * wy * i16::from_le_bytes([t.data[at], t.data[at + 1]]) as f64;
            }
        }
        Some(1737.4 + sum * 0.0005)
    }
    pub fn point(&self, xyz: V) -> V {
        let r = norm(xyz);
        let lat = (xyz[2] / r).asin().to_degrees();
        let lon = xyz[1].atan2(xyz[0]).to_degrees();
        let h = if let Some(h) = self.regional_radius(lat, lon) {
            h
        } else if self.data.len() == 1 {
            sample(&self.data[0], 23040, 11520, 64., lat, lon)
        } else {
            let (tx, ty) = (46080, 23040);
            sample_with(2 * tx, 2 * ty, 256., lat, lon, |row, col| {
                let t = &self.data[(row / ty) * 2 + col / tx];
                let at = ((row % ty) * tx + col % tx) * 2;
                i16::from_le_bytes([t[at], t[at + 1]])
            })
        };
        mul(xyz, h / r)
    }
    /// Pixels per degree of the global terrain grid in use.
    pub fn pixels_per_degree(&self) -> f64 {
        self.ppd
    }
    /// Pixels per degree of the regional tiles (0 when there are none).
    pub fn regional_pixels_per_degree(&self) -> f64 {
        self.regional_ppd
    }
    /// Whether a point (degrees) is sampled from the regional tiles.
    pub fn is_regional(&self, lat: f64, lon: f64) -> bool {
        self.regional_radius(lat, lon).is_some()
    }
}
fn with_regional(label: String, names: &str) -> String {
    if names.is_empty() {
        label
    } else {
        format!("/* Regional tiles used where they cover all bilinear neighbours: {names} */\n{label}")
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn pixel_registration_scale_and_longitude_seam() {
        let mut d = vec![];
        for i in 0..8i16 {
            d.extend((i * 2).to_le_bytes());
        }
        assert!((sample(&d, 4, 2, 1. / 90., 45., 45.) - 1737.4).abs() < 1e-12);
        assert!((sample(&d, 4, 2, 1. / 90., 0., 0.) - 1737.4035).abs() < 1e-12);
        for l in [-360., 0., 360.] {
            assert!((sample(&d, 4, 2, 1. / 90., 0., l) - 1737.4035).abs() < 1e-12);
        }
    }
    #[test]
    fn regional_tiles_are_seamless_and_override_the_global_map() {
        // Two 2x2-pixel tiles at 1 pixel/degree, side by side at lon 10-12 and 12-14, lat 88-90 N.
        let dir = std::env::temp_dir().join(format!("terrain-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (lon0, base) in [(10, 0i16), (12, 4)] {
            let name = format!("ldem_1_88n_90n_{lon0:03}_{:03}", lon0 + 2);
            let lbl = format!(
                "SAMPLE_TYPE = LSB_INTEGER\nSAMPLE_BITS = 16\nUNIT                  = METER\nSCALING_FACTOR        = 0.5\nOFFSET = 1737400.\nLINES = 2\nLINE_SAMPLES = 2\nMAP_RESOLUTION = 1 <pix/deg>\nMAXIMUM_LATITUDE = 90 <deg>\nWESTERNMOST_LONGITUDE = {lon0} <deg>\nCENTER_LONGITUDE = 180. <deg>\nLINE_PROJECTION_OFFSET = 89.5 <pix>\nSAMPLE_PROJECTION_OFFSET = {} <pix>\nCOORDINATE_SYSTEM_NAME = \"MEAN EARTH/POLAR AXIS OF DE421\"\n",
                180. - lon0 as f64 - 0.5
            );
            std::fs::write(dir.join(format!("{name}.lbl")), lbl).unwrap();
            let px: Vec<u8> = [base, base + 2, base, base + 2].iter().flat_map(|v| v.to_le_bytes()).collect();
            std::fs::write(dir.join(format!("{name}.img")), px).unwrap();
        }
        let (regional, regional_ppd, names) = open_regional(&dir, 0.).unwrap();
        assert_eq!(names, "ldem_1_88n_90n_010_012, ldem_1_88n_90n_012_014");
        let t = Terrain { data: vec![], ppd: 64., label: String::new(), regional, regional_ppd };
        // Columns 10..13 hold DN 0, 2, 4, 6: linear across the seam at 12 E.
        for (lon, dn) in [(10.5, 0.), (11.25, 1.5), (12., 3.), (12.75, 4.5), (13.5, 6.)] {
            let r = t.regional_radius(89., lon).unwrap();
            assert!((r - (1737.4 + dn * 0.0005)).abs() < 1e-12, "lon {lon}: {r}");
        }
        assert!(t.regional_radius(89., 10.2).is_none());
        assert!(t.regional_radius(89., 13.8).is_none());
        assert!(t.regional_radius(88.2, 11.).is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
