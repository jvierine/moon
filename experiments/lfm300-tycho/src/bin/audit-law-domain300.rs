use anyhow::{ensure, Result};
use lunar_sar::{patch_focus::frame::Frame, read_vec, scattering::EmpiricalProfile};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let old = EmpiricalProfile::from_product(&hdf5::File::open(&a[1])?)?;
    let new = EmpiricalProfile::from_product(&hdf5::File::open(&a[2])?)?;
    let h = hdf5::File::open(&a[3])?;
    let xyz = read_vec(&h, "surface_xyz_km")?;
    let g = hdf5::File::open(&a[4])?;
    let frames = read_vec(&g, "mid_frames")?;
    let (mut lo, mut hi) = (90f64, 0f64);
    for f in frames.chunks_exact(36) {
        let f = Frame {
            data: f.try_into().unwrap(),
        };
        for p in xyz.chunks_exact(3) {
            let t = f
                .incidence_cos(p.try_into().unwrap())
                .clamp(-1., 1.)
                .acos()
                .to_degrees();
            lo = lo.min(t);
            hi = hi.max(t);
        }
    }
    lo -= 1.;
    hi += 1.;
    let r0 = old.value(45f64.to_radians()).unwrap();
    let r1 = new.value(45f64.to_radians()).unwrap();
    let mut error = 0f64;
    for k in 0..=10000 {
        let t = (lo + (hi - lo) * k as f64 / 10000.).to_radians();
        let a = old.value(t).unwrap() / r0;
        let b = new.value(t).unwrap() / r1;
        error = error.max(((a / b).sqrt() - 1.).abs());
    }
    println!("Padded Tycho incidence domain {lo:.3}–{hi:.3} deg; maximum relative gain change after central-cap mask {error:.6e}");
    ensure!(error < 1e-12, "normalization changed in patch: rerun focus");
    Ok(())
}
