use anyhow::Result;
use lunar_sar::{cheby::fit, frame::Frame, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let h = hdf5::File::open(p.join("healpix/frames.h5"))?;
    let frames: Vec<Frame> = read_vec(&h, "frames")?
        .chunks_exact(36)
        .map(|x| Frame {
            data: x.try_into().unwrap(),
        })
        .collect();
    let mut cf = vec![];
    for k in 0..3 {
        cf.extend(fit(&frames.iter().map(|f| f.view()[k]).collect::<Vec<_>>()));
    }
    let law = hdf5::File::open(p.join("scattering/scattering-law.h5"))?;
    let params = read_vec(&law, "parameters")?;
    let reference = scatter::law(45., &params);
    let gain: Vec<_> = (0..=8192)
        .map(|i| (reference / scatter::law((i as f64 / 8192.).acos().to_degrees(), &params)).sqrt())
        .collect();
    let out = hdf5::File::create(p.join("focused-globe-o7/amplitude-law.h5"))?;
    save_vec(&out, "view_coefficients", &cf)?;
    save_vec(&out, "amplitude_gain_mu", &gain)?;
    text(&out,"normalization","Complex amplitude multiplier sqrt(S(45deg)/S(theta)); empirical smooth robust law, evaluated at each pulse and surface point. Noise variance multiplied by gain squared.")?;
    Ok(())
}
