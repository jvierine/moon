//! Held-out Faraday proof of calibration transfer. Fit one factor per channel on
//! Montes Jura and Mare Crisium and apply those factors to Faraday only.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use rustplotlib::*;
use std::collections::BTreeMap;
use std::path::Path;

fn tiles(root: &Path, region: &str, pol: &str) -> Result<(Vec<[f64; 6]>, f64)> {
    let h = hdf5::File::open(root.join(format!("pds-{region}-observed-{pol}.h5")))?;
    let ds = h.dataset("tile_comparison")?;
    ensure!(ds.shape().len() == 2 && ds.shape()[1] == 6);
    let data = ds
        .read_raw::<f64>()?
        .chunks_exact(6)
        .map(|row| row.try_into().unwrap())
        .collect();
    Ok((data, read_vec(&h, "ratio_db_summary")?[0]))
}

fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        a.len() == 4,
        "usage: fast-anchor-map COMPARISONS OUT_H5 OUT_PNG"
    );
    let root = Path::new(&a[1]);
    let mut channels = Vec::new();
    let mut offsets = Vec::new();
    for pol in ["oc", "sc"] {
        let (_, jura) = tiles(root, "jura", pol)?;
        let (_, cris) = tiles(root, "cris", pol)?;
        let (faraday, held) = tiles(root, "fara", pol)?;
        let db = (jura + cris) / 2.;
        let factor = 10_f64.powf(db / 10.);
        println!(
            "{pol}: factor {factor:.5e} ({db:+.3} dB), held-out bias {:+.3} dB",
            db - held
        );
        offsets.push(db);
        channels.push(
            faraday
                .into_iter()
                .map(|[x, y, p, _reference, _incidence, count]| {
                    ((x as i64, y as i64), (factor * p, count))
                })
                .collect::<BTreeMap<_, _>>(),
        );
    }
    let range = |axis: usize| {
        let coordinate = |&(x, y): &(i64, i64)| if axis == 0 { x } else { y };
        let values = channels.iter().flat_map(|m| m.keys()).map(coordinate);
        let lo = values.clone().min().unwrap();
        let hi = values.max().unwrap();
        (lo, hi, (1 + (hi - lo) / 32) as usize)
    };
    let (x0, _, w) = range(0);
    let (y0, _, h) = range(1);
    let east: Vec<_> = (0..=w).map(|i| (x0 - 16 + 32 * i as i64) as f64).collect();
    let north: Vec<_> = (0..=h).map(|i| (y0 - 16 + 32 * i as i64) as f64).collect();
    let out = hdf5::File::create_excl(&a[2])?;
    save_vec(&out, "x0_km", &[east[0]])?;
    save_vec(&out, "y0_km", &[north[0]])?;
    save_vec(&out, "pixel_km", &[32.])?;
    save_vec(&out, "centre_lon_lat_deg", &[0., -5.])?;
    save_vec(&out, "oc_sc_scale_db", &offsets)?;
    text(&out,"method","Observed-incidence, PDS-referenced sigma0 at 32 km sampling; scale averaged in dB across Montes Jura and Mare Crisium. Faraday is held out. PDS absolute scale up to 3 dB uncertainty. RCS is integrated over the matched 1 km cells inside each tile.")?;
    let pw = 65.;
    let ph = pw * h as f64 / w as f64;
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 188.,
        font_pt: 9.,
    });
    fig.height_mm = ph + 31.;
    for (i, (pol, grid)) in ["oc", "sc"].into_iter().zip(channels).enumerate() {
        let mut p = vec![f64::NAN; w * h];
        let mut area = vec![0.; w * h];
        for ((x, y), (sigma0, count)) in grid {
            let k = ((y - y0) / 32) as usize * w + ((x - x0) / 32) as usize;
            p[k] = sigma0;
            area[k] = count * 1e6;
        }
        let rcs: Vec<_> = p.iter().zip(&area).map(|(p, a)| p * a).collect();
        for (label, data) in [
            ("sigma0", &p),
            ("cross_section_m2", &rcs),
            ("contributing_area_m2", &area),
        ] {
            out.new_dataset::<f64>()
                .shape((h, w))
                .create(format!("{pol}_{label}").as_str())?
                .write_raw(data)?;
        }
        let db: Vec<_> = p.iter().map(|v| 10. * v.log10()).collect();
        let mut finite: Vec<_> = db.iter().copied().filter(|p| p.is_finite()).collect();
        finite.sort_by(f64::total_cmp);
        let (lo, hi) = (finite[finite.len() / 100], finite[finite.len() * 99 / 100]);
        let scale = fig.scale(Scale::new(
            [lo, hi],
            Normalization::Linear,
            lunar_sar::power_colormap(),
        )?);
        let pixels = db
            .into_iter()
            .map(|v| if v.is_finite() { v.clamp(lo, hi) } else { lo })
            .collect();
        let left = 27. + 90. * i as f64;
        let mut panel = Panel::new(
            Rect::new(left, 5., pw, ph),
            Axes::new(
                [east[0], east[w]],
                [north[0], north[h]],
                "East (km)",
                "North (km)",
            ),
        );
        panel.push(Layer::Pcolormesh(Field::new(
            east.clone(),
            north.clone(),
            pixels,
            scale,
        )?));
        fig.panels.push(panel);
        let ticks = (lo.ceil() as i32..=hi.floor() as i32)
            .filter(|n| n % 4 == 0)
            .map(f64::from)
            .collect();
        let mut bar = Colorbar::new(
            Rect::new(left, ph + 14., pw, 2.5),
            scale,
            format!("{} $\\sigma^0$ (dB)", pol.to_uppercase()),
            ticks,
        );
        bar.horizontal = true;
        fig.colorbars.push(bar);
    }
    fig.save(&a[3])?;
    Ok(())
}
