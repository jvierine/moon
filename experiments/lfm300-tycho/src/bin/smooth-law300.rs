use anyhow::{ensure, Result};
use lunar_sar::{read_vec, scattering::EmpiricalProfile, text};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(a[1] != a[2], "retain the measured input");
    std::fs::copy(&a[1], &a[2])?;
    let h = hdf5::File::open_rw(&a[2])?;
    let x = read_vec(&h, "incidence_angle_rad")?;
    let y = read_vec(&h, "empirical_relative_scattering")?;
    let m = EmpiricalProfile::smooth_fit(x, y.clone())?;
    h.dataset("model_relative_scattering")?
        .write_raw(&m.log_power.iter().map(|v| v.exp()).collect::<Vec<_>>())?;
    let r = m.value(45f64.to_radians()).unwrap();
    h.dataset("parameters")?.write_raw(
        &(0..90)
            .map(|i| {
                m.value((i as f64 + 0.5).to_radians())
                    .map(|p| 10. * (p / r).log10())
                    .unwrap_or(f64::NAN)
            })
            .collect::<Vec<_>>(),
    )?;
    let change = m
        .log_power
        .iter()
        .zip(&y)
        .map(|(a, b)| 10. / 10f64.ln() * (a - b.ln()).abs())
        .fold(0f64, f64::max);
    h.dataset("maximum_smoothing_change_db")?
        .write_raw(&[change])?;
    let policy="Penalized fit in log power; curvature penalty 64 in degree coordinates; first and last two node weights 1000; measured powers retained unchanged; no extrapolation.";
    if h.attr_names()?.iter().any(|v| v == "smoothing_policy") {
        h.attr("smoothing_policy")?
            .write_scalar(&policy.parse::<hdf5::types::VarLenUnicode>()?)?;
    } else {
        text(&h, "smoothing_policy", policy)?;
    }
    let old = h
        .attr("model")?
        .read_scalar::<hdf5::types::VarLenUnicode>()?
        .to_string();
    let description = old.replace(
        "Flexible log-power smoothing, <=0.35 dB node changes.",
        policy,
    );
    h.attr("model")?
        .write_scalar(&description.parse::<hdf5::types::VarLenUnicode>()?)?;
    println!("Maximum smooth-fit departure from measured power: {change:.4} dB");
    Ok(())
}
