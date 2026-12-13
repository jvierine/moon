//! Display paired calibrated powers and the optical reference on 1 km cells.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 6,
        "plot-fast-polarizations MORETUS_H5 MORETUS_LROC_H5 PLATO_H5 PLATO_LROC_H5 FIGURE"
    );
    let mut fig = Figure::new(IntendedUse::Custom {
        width_mm: 262.,
        font_pt: 9.,
    });
    fig.height_mm = 155.;
    let titles = ["OC", "SC", "OC/SC", "LROC WAC"];
    let limits = [[-38., -12.], [-43., -13.], [-4., 10.], [0., 1.]];
    let scales = limits.map(|r| {
        fig.scale(Scale::new(r, Normalization::Linear, lunar_sar::power_colormap()).unwrap())
    });
    for field in 0..2 {
        let map = hdf5::File::open(&args[1 + 2 * field])?;
        let lroc = hdf5::File::open(&args[2 + 2 * field])?;
        ensure!(
            map.dataset("oc_sigma0")?.shape() == [400, 400]
                && map.dataset("sc_sigma0")?.shape() == [400, 400]
                && lroc.dataset("lroc_wac")?.shape() == [400, 400]
        );
        let centre = read_vec(&map, "centre_lon_lat_deg")?;
        ensure!(
            read_vec(&map, "pixel_km")? == [0.25]
                && centre == read_vec(&lroc, "centre_lon_lat_deg")?
        );
        let oc = map.dataset("oc_sigma0")?.read_raw::<f32>()?;
        let sc = map.dataset("sc_sigma0")?.read_raw::<f32>()?;
        let wac = read_vec(&lroc, "lroc_wac")?;
        let mut band: [Vec<f64>; 4] = std::array::from_fn(|_| Vec::with_capacity(10_000));
        for y in 0..100 {
            for x in 0..100 {
                let (mut a, mut b, mut light, mut n, mut nl) = (0., 0., 0., 0, 0);
                for j in 0..4 {
                    for i in 0..4 {
                        let k = (4 * y + j) * 400 + 4 * x + i;
                        if oc[k].is_finite() && sc[k].is_finite() {
                            a += f64::from(oc[k]);
                            b += f64::from(sc[k]);
                            n += 1;
                        }
                        if wac[k].is_finite() {
                            light += wac[k];
                            nl += 1;
                        }
                    }
                }
                for (k, p) in [
                    a / n as f64,
                    b / n as f64,
                    if a > 0. && b > 0. { a / b } else { f64::NAN },
                ]
                .into_iter()
                .enumerate()
                {
                    band[k].push(if p > 0. { 10. * p.log10() } else { f64::NAN });
                }
                band[3].push(light / nl as f64);
            }
        }
        let mut vals = band[3]
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .collect::<Vec<_>>();
        vals.sort_by(f64::total_cmp);
        ensure!(vals.len() > 100);
        let (lo, hi) = (vals[vals.len() / 100], vals[99 * vals.len() / 100]);
        ensure!(hi > lo);
        for v in &mut band[3] {
            *v = (*v - lo) / (hi - lo);
        }
        let ex = read_vec(&map, "x0_km")?[0];
        let ey = read_vec(&map, "y0_km")?[0];
        for (i, v) in band.into_iter().enumerate() {
            let left = 17. + i as f64 * 63.;
            let top = 10. + field as f64 * 62.;
            let ylabel = if i == 0 {
                ["Moretus north (km)", "Plato north (km)"][field]
            } else {
                ""
            };
            let mut p = Panel::new(
                Rect::new(left, top, 48., 48.),
                Axes::new(
                    [ex, ex + 100.],
                    [ey, ey + 100.],
                    if field == 1 { "East (km)" } else { "" },
                    ylabel,
                ),
            );
            let edge = |a: f64| (0..=100).map(|j| a + j as f64).collect::<Vec<_>>();
            p.push(Layer::Pcolormesh(Field::new(
                edge(ex),
                edge(ey),
                v,
                scales[i],
            )?));
            fig.panels.push(p);
            if field == 0 {
                fig.labels.push(Label::new(titles[i], left + 24., 3.));
            }
        }
    }
    for i in 0..3 {
        let mut bar = Colorbar::new(
            Rect::new(17. + 63. * i as f64, 139., 48., 2.),
            scales[i],
            [r"OC $\sigma^0$ (dB)", r"SC $\sigma^0$ (dB)", "OC/SC (dB)"][i],
            vec![
                limits[i][0],
                (limits[i][0] + limits[i][1]) * 0.5,
                limits[i][1],
            ],
        );
        bar.horizontal = true;
        fig.colorbars.push(bar);
    }
    fig.save(&args[5])?;
    Ok(())
}
