//! Measure displacement of the older, finer October reduction against the later delay-corrected grid.
use anyhow::{ensure, Result};
const W: usize = 6560;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a.len() == 4, "fast-focus-ties EARLY LATE TIES_H5");
    let out = hdf5::File::create_excl(&a[3])?;
    for key in ["oc_power", "sc_power"] {
        let read = |path: &str| -> Result<Vec<f32>> {
            let f = hdf5::File::open(path)?;
            let d = f.dataset(key)?;
            ensure!(d.shape() == [W, W]);
            let mut v = d.read_raw::<f32>()?;
            for q in &mut v {
                *q = q.ln();
            }
            Ok(v)
        };
        let old = read(&a[1])?;
        let new = read(&a[2])?;
        let mut rows = Vec::new();
        for y in (205..W).step_by(410) {
            for x in (205..W).step_by(410) {
                let mut best = (-1., 0, 0);
                for dy in -8..=8i32 {
                    for dx in -12..=12i32 {
                        let (mut xx, mut yy, mut xy, mut n) = (0., 0., 0., 0);
                        for j in (y - 180..y + 180).step_by(8) {
                            for i in (x - 180..x + 180).step_by(8) {
                                let h = j * W + i;
                                let l = (h as i32 + dx + dy * W as i32) as usize;
                                for d in [6, 6 * W] {
                                    let p = old[h] - old[h + d];
                                    let q = new[l] - new[l + d];
                                    if p.is_finite() && q.is_finite() {
                                        let p = p.clamp(-2., 2.);
                                        let q = q.clamp(-2., 2.);
                                        xx += p * p;
                                        yy += q * q;
                                        xy += p * q;
                                        n += 1;
                                    }
                                }
                            }
                        }
                        let r = xy / (xx * yy).sqrt();
                        if n > 1200 && r > best.0 {
                            best = (r, dx, dy)
                        }
                    }
                }
                rows.extend([x as f32, y as f32, best.1 as f32, best.2 as f32, best.0]);
                print!("{:3},{:2} ", best.1, best.2);
            }
            println!();
        }
        out.new_dataset::<f32>()
            .shape((256, 5))
            .create(key)?
            .write_raw(&rows)?;
    }
    Ok(())
}
