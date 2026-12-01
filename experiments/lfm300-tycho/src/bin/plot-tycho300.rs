use anyhow::{ensure, Result};
use lunar_sar::read_vec;
use rustplotlib::*;
use std::path::Path;
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().collect();
    let h = hdf5::File::open(Path::new(&args[1]))?;
    let east = read_vec(&h, "pooled_east_km")?;
    let north = read_vec(&h, "pooled_north_km")?;
    let all_power = read_vec(
        &h,
        if std::env::var_os("MOON_RAW").is_some() {
            "pooled_look_power"
        } else {
            "pooled_normalized_look_power"
        },
    )?;
    let look: usize = std::env::args().nth(3).unwrap_or("0".into()).parse()?;
    let pixels = east.len() * north.len();
    ensure!(
        pixels > 0 && look < all_power.len() / pixels,
        "invalid look index"
    );
    let power = &all_power[look * pixels..(look + 1) * pixels];
    let times = read_vec(&h, "utc_look_start_end_s")?;
    let utc = |t: f64| {
        chrono::DateTime::from_timestamp(t as i64, 0)
            .unwrap()
            .format("%H:%M")
            .to_string()
    };
    let _center = read_vec(&h, "centre_lon_lat_deg")?;
    let mut sorted: Vec<_> = all_power
        .iter()
        .copied()
        .filter(|v| v.is_finite() && *v > 0.)
        .collect();
    ensure!(!sorted.is_empty(), "patch has no measured power");
    sorted.sort_unstable_by(f64::total_cmp);
    let median = sorted[sorted.len() / 2];
    let db = |p: f64| 10. * (p / median).log10();
    let lo = db(sorted[sorted.len() / 100]);
    let hi = db(sorted[sorted.len() * 99 / 100]);
    ensure!(lo < hi);
    let edges = |centers: &[f64]| {
        let step = centers[1] - centers[0];
        (0..=centers.len())
            .map(|i| centers[0] + (i as f64 - 0.5) * step)
            .collect::<Vec<_>>()
    };
    let mut fig = Figure::new(IntendedUse::ArticleWide);
    fig.width_mm = 150.;
    fig.height_mm = 167.;
    fig.raster_dpi = 220.;
    let scale = fig.scale(Scale::new(
        [lo, hi],
        Normalization::Linear,
        ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])?,
    )?);
    let xe = edges(&east);
    let ye = edges(&north);
    let mut ax = Axes::new(
        [xe[0], *xe.last().unwrap()],
        [ye[0], *ye.last().unwrap()],
        "East of patch centre (km)",
        "North of patch centre (km)",
    );
    let ticks = |e: &[f64]| {
        let step = if e.last().unwrap() - e[0] < 12. {
            2.
        } else {
            30.
        };
        ((e[0] / step).ceil() as i32..=(e.last().unwrap() / step).floor() as i32)
            .map(|i| i as f64 * step)
            .collect::<Vec<_>>()
    };
    ax.xticks = ticks(&xe);
    ax.yticks = ticks(&ye);
    let mut panel = Panel::new(Rect::new(22., 12., 114., 114.), ax);
    panel.push(Layer::Pcolormesh(Field::new(
        edges(&east),
        edges(&north),
        power
            .iter()
            .copied()
            .map(|v| if v.is_finite() && v > 0. { db(v) } else { lo })
            .collect(),
        scale,
    )?));
    if let Some(path) = args.get(4) {
        let coefficients: Vec<Vec<f64>> = serde_json::from_reader(std::fs::File::open(path)?)?;
        ensure!(coefficients.len() == 4 && coefficients.iter().all(|c| c.len() == 24 * 13));
        let midpoint = (times[2 * look] + times[2 * look + 1]) * 0.5 - times[0];
        let block = (midpoint / 600.) as usize;
        let x = (midpoint.rem_euclid(600.) - 300.) / 300.;
        let delay =
            |k: usize| lunar_sar::cheby::eval(&coefficients[k][13 * block..13 * (block + 1)], x);
        // Secants over 10 km centered on the patch suppress individual terrain slopes.
        let dx = (delay(1) - delay(0)) / (east[130] - east[110]);
        let dy = (delay(3) - delay(2)) / (north[130] - north[110]);
        let magnitude = dx.hypot(dy);
        ensure!(
            magnitude > 0. && magnitude.is_finite(),
            "undefined range direction"
        );
        let (u, v) = (dx / magnitude, dy / magnitude);
        let tail = [-38., -39.];
        let tip = [tail[0] + 16. * u, tail[1] + 16. * v];
        let wing = |sign: f64| {
            [
                tip[0] - 5. * u - sign * 3. * v,
                tip[1] - 5. * v + sign * 3. * u,
            ]
        };
        for (color, width) in [("#000000", 4.), ("#ffffff", 2.)] {
            for points in [vec![tail, tip], vec![wing(-1.), tip, wing(1.)]] {
                let mut line = Line::new(points, color);
                line.width_pt = width;
                panel.push(Layer::Line(line));
            }
        }
        fig.labels
            .push(Label::new("Arrow: increasing slant range", 79., 145.));
    }
    fig.panels.push(panel);
    fig.labels.push(Label::new(
        format!(
            "Tycho: 300 kHz; 1 km pixels | {}–{} UTC, 26 Nov 2026",
            utc(times[2 * look]),
            utc(times[2 * look + 1])
        ),
        79.,
        5.,
    ));
    let mut bar = Colorbar::new(
        Rect::new(22., 150., 114., 2.),
        scale,
        "Power relative to patch median (dB)",
        ((lo / 2.).ceil() as i32..=(hi / 2.).floor() as i32)
            .map(|x| 2. * x as f64)
            .collect(),
    );
    bar.horizontal = true;
    fig.colorbars.push(bar);
    fig.save(Path::new(&args[2]))?;
    Ok(())
}
