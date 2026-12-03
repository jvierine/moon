//! Brightest points of a mosaic raster (3 x 3 mean of linear power), separated by at least SEP
//! degrees: bright-points MOSAIC_H5 [N] [SEP_DEG]. Prints lon, lat and dB.
use anyhow::Result;
use lunar_sar::read_vec;

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("power_db")?;
    let (ny, nx) = (ds.shape()[0], ds.shape()[1]);
    let db = ds.read_raw::<f32>()?;
    let lr = read_vec(&h, "lon_range_deg")?;
    let br = read_vec(&h, "lat_range_deg")?;
    let ppd = read_vec(&h, "pixels_per_degree")?[0];
    let n: usize = a.get(2).map(|s| s.parse()).transpose()?.unwrap_or(5);
    let sep: f64 = a.get(3).map(|s| s.parse()).transpose()?.unwrap_or(0.5);
    let lin: Vec<f64> = db.iter().map(|v| if v.is_finite() { 10f64.powf(*v as f64 / 10.) } else { 0. }).collect();
    let mut cand: Vec<(f64, usize, usize)> = Vec::new();
    for j in 1..ny - 1 {
        for i in 1..nx - 1 {
            let mut s = 0.;
            for dj in 0..3 {
                for di in 0..3 {
                    s += lin[(j + dj - 1) * nx + i + di - 1];
                }
            }
            cand.push((s / 9., i, j));
        }
    }
    cand.sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut out: Vec<(f64, f64, f64)> = Vec::new();
    for (v, i, j) in cand {
        let (lo, la) = (lr[0] + (i as f64 + 0.5) / ppd, br[1] - (j as f64 + 0.5) / ppd);
        if out.iter().all(|o| (o.0 - lo).hypot(o.1 - la) > sep) {
            out.push((lo, la, 10. * v.log10()));
            println!("{lo:.4} {la:.4} {:.1}", 10. * v.log10());
            if out.len() == n {
                break;
            }
        }
    }
    Ok(())
}
