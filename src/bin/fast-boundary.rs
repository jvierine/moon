//! Compare two final transfers on identical signed, equal-area FAST pixels.
//! The section crosses the western edge artifact in the October 18 wide mosaic.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

fn cut(path: &str, channel: &str) -> Result<Vec<f64>> {
    let h = hdf5::File::open(path)?;
    ensure!(
        read_vec(&h, "pixel_km")?[0] == 1.
            && read_vec(&h, "x0_km")?[0] == -2600.
            && read_vec(&h, "y0_km")?[0] == -2600.
    );
    let ds = h.dataset(channel)?;
    ensure!(ds.shape() == [5200, 5200]);
    let map = ds.read_raw::<f32>()?;
    let mut means = vec![];
    for j in (2600..3080).step_by(16) {
        let mut sum = 0.;
        for y in j..j + 16 {
            // 32 km centred at x = -996 km. Require every signed estimate.
            for x in 1588..1620 {
                sum += map[5200 * y + x] as f64;
            }
        }
        ensure!(sum.is_finite() && sum > 0.);
        means.push(10. * (sum / 512.).log10());
    }
    Ok(means)
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 5,
        "fast-boundary WIDE_BEFORE_TRANSFER OLD_WIDE NEW_WIDE PLOT"
    );
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 190.,
        font_pt: 9.,
    });
    fig.height_mm = 86.;
    for (ch, key) in ["oc_sigma0", "sc_sigma0"].into_iter().enumerate() {
        let base = cut(&a[1], key)?;
        let mut p = Panel::new(
            Rect::new(15. + 92. * ch as f64, 11., 76., 55.),
            Axes::new(
                [0., 480.],
                [-1., 12.],
                "Northing (km)",
                if ch == 0 { "Gain correction (dB)" } else { "" },
            ),
        );
        let colors = ["#ac481e", "#006d86"];
        for i in 0..2 {
            let out = cut(&a[i + 2], key)?;
            let pts: Vec<_> = out
                .iter()
                .zip(&base)
                .enumerate()
                .map(|(j, (v, b))| [(j * 16 + 8) as f64, v - b])
                .collect();
            println!("{key} version {} northing 184 to 312 km: input {:.2} to {:.2}, gain {:.2} to {:.2}, output {:.2} to {:.2} dB",i+10,base[11],base[19],pts[11][1],pts[19][1],out[11],out[19]);
            p.push(Layer::Line(Line::new(pts, colors[i])));
        }
        p.legend = Some(Legend::new(vec![
            LegendEntry::line("Previous", colors[0]),
            LegendEntry::line("Revised", colors[1]),
        ]));
        fig.labels.push(Label::new(
            if ch == 0 {
                "Opposite circular"
            } else {
                "Same circular"
            },
            53. + 92. * ch as f64,
            4.,
        ));
        fig.panels.push(p);
    }
    fig.save(&a[4])?;
    Ok(())
}
