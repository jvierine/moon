use anyhow::Result;
use lunar_sar::*;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    let f = hdf5::File::open(dir.join("incidence-statistics.h5"))?;
    let s = read_vec(&f, "power_sums")?;
    let n = read_vec(&f, "noise_sums")?;
    let (mut angles, mut raw, mut corrected, mut blocksnr) = (
        vec![0.; 90],
        vec![0.; 90],
        vec![0.; 90],
        vec![f64::NAN; 12 * 90],
    );
    for k in 0..90 {
        let (mut count, mut sr, mut sc, mut sa) = (0., 0., 0., 0.);
        for b in 0..12 {
            let p = (b * 90 + k) * 5;
            let noise = n[2 * b] / n[2 * b + 1];
            let nn = s[p + 3];
            if nn == 0. {
                continue;
            }
            let r = (s[p] / noise - nn) / nn;
            let c = (s[p + 1] / noise - s[p + 2]) / nn;
            count += nn;
            sr += r * nn;
            sc += c * nn;
            sa += s[p + 4];
            blocksnr[b * 90 + k] = c;
        }
        angles[k] = sa / count;
        raw[k] = sr / count;
        corrected[k] = sc / count;
    }
    let (params, rms) = scatter::fit(&angles, &corrected);
    let reference = scatter::law(45., &params);
    let model: Vec<_> = angles.iter().map(|a| scatter::law(*a, &params)).collect();
    let out = hdf5::File::create(dir.join("scattering-law.h5"))?;
    for (k, v) in [
        ("incidence_deg", angles.clone()),
        ("excess_snr_raw", raw.clone()),
        ("excess_snr_range_area_corrected", corrected.clone()),
        ("model_excess_snr", model.clone()),
        ("parameters", params.clone()),
        ("reference", vec![45., reference]),
        ("fit_rms_db", vec![rms]),
        ("block_excess_snr", blocksnr),
        (
            "robust_weights",
            scatter::weights(&angles, &corrected, &params),
        ),
    ] {
        save_vec(&out, k, &v)?;
    }
    text(&out,"model","Custom empirical smooth log-power law. Ninety one-degree log10-power nodes fitted with Huber IRLS and a squared second-difference penalty lambda=100. Huber threshold 1.5*max(1.4826*MAD,0.2dB). Fit excludes incidence below 3 degrees. Cubic Hermite interpolation between nodes; a quadratic continuation with zero derivative at normal incidence. No prescribed physical scattering law.")?;
    text(&out,"normalization","Aspect-flattened excess SNR = (P/N-1)*S(45deg)/S(theta). Retain signed values and separately account for spatial resolution / pixel-area Jacobian in focused maps. Angle-law correction does not improve thermal detection significance.")?;
    text(&out, "implementation", include_str!("fit-scattering.rs"))?;
    text(&out, "fit_implementation", include_str!("../scatter.rs"))?;
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 220.;
    fig.height_mm = 145.;
    fig.raster_dpi = 180.;
    let mut ax = Axes::new(
        [0., 90.],
        [-5., 55.],
        "Incidence angle (degrees)",
        "Noise-subtracted excess SNR (dB)",
    );
    ax.xticks = vec![0., 15., 30., 45., 60., 75., 90.];
    ax.yticks = vec![0., 10., 20., 30., 40., 50.];
    let mut panel = Panel::new(Rect::new(25., 23., 185., 92.), ax);
    panel.push(Layer::Line(Line::new(
        angles
            .iter()
            .zip(&corrected)
            .map(|(a, s)| [*a, if *s > 0. { 10. * s.log10() } else { f64::NAN }])
            .collect(),
        "#166ca0",
    )));
    panel.push(Layer::Line(Line::new(
        (20..=890)
            .map(|i| {
                let t = i as f64 / 10.;
                [t, 10. * scatter::law(t, &params).log10()]
            })
            .collect(),
        "#d77416",
    )));
    let mut measured = Label::new("Measured annular mean", 165., 35.);
    measured.color = "#166ca0".into();
    panel.labels.push(measured);
    let mut fitted = Label::new("Robust smooth empirical fit", 165., 42.);
    fitted.color = "#d77416".into();
    panel.labels.push(fitted);
    fig.panels.push(panel);
    fig.heading(
        "Lunar empirical scattering law",
        Some("Sanya, 19:00–20:00 UTC, 27 November 2026; 4 MHz LFM"),
    )?;
    fig.labels.push(Label::new(
        "Finite-range and annulus-area corrected; antenna illumination retained",
        110.,
        135.,
    ));
    fig.save(dir.join("scattering-law.png"))?;
    println!(
        "Robust smooth empirical log-power law; {} nodes; Huber loss; curvature penalty lambda=100",
        params.len()
    );
    println!("fit RMS {rms:.4} dB; reference excess SNR {reference:.6}");
    for t in [0., 5., 10., 20., 30., 45., 60., 75., 80., 85., 88.] {
        let m = scatter::law(t, &params);
        println!(
            "{t:5.1} deg: {m:12.5} linear, {:8.3} dB, multiplier to45 {:9.3}",
            10. * m.log10(),
            reference / m
        );
    }
    Ok(())
}
