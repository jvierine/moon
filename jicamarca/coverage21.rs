fn load(path: &str) -> Vec<u8> {
    let idx = std::fs::read_to_string(format!("{path}/index.json")).unwrap();
    let mut a = vec![0; 11520 * 5760];
    let data = std::fs::read(format!("{path}/level-5.pack")).unwrap_or_default();
    for (i, key) in idx
        .split("\"5\":[")
        .nth(1)
        .unwrap()
        .split(']')
        .next()
        .unwrap()
        .split(',')
        .enumerate()
    {
        let key = key.trim().trim_matches('"');
        let (x, y) = key.split_once('_').unwrap();
        let x = x.parse::<usize>().unwrap();
        let y = y.parse::<usize>().unwrap();
        let bytes = if data.is_empty() {
            std::fs::read(format!("{path}/5/{key}.bin")).unwrap()
        } else {
            data[i * 32400..][..32400].to_vec()
        };
        if bytes.len() != 32400 {
            println!("{path} {key} {}", bytes.len());
            continue;
        }
        for j in 0..180 {
            a[(180 * y + j) * 11520 + 180 * x..][..180].copy_from_slice(&bytes[180 * j..][..180]);
        }
    }
    a
}
use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let audit = hdf5::File::open("scan21-audit.h5")?;
    let verify = hdf5::File::open("scan21-delivered.h5")?;
    let map = load("jro-pol-v21");
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 180.,
        font_pt: 11.,
    });
    f.width_mm = 180.;
    f.height_mm = 190.;
    f.raster_dpi = 190.;
    let mut lut: Vec<_> = (0..200)
        .map(|k| [0.17 + 0.57 * k as f64 / 199.; 3])
        .collect();
    lut.extend([[1., 1., 1.], [0.05, 0.85, 0.95], [0., 0.09, 0.14]]);
    let id = f.scale(Scale::new(
        [0., 202.],
        Normalization::Linear,
        ColorMap::listed(lut)?,
    )?);
    let mut pixels = vec![200.; 1000 * 1000];
    let (sb, cb) = (-0.0871914682f64).sin_cos();
    let l = -0.108663;
    for (i, v) in pixels.iter_mut().enumerate() {
        let x = ((i % 1000) as f64 - 499.5) / 485.;
        let y = ((i / 1000) as f64 - 499.5) / 485.;
        if x * x + y * y >= 1. {
            continue;
        }
        let z = (1. - x * x - y * y).sqrt();
        let b = (y * cb + z * sb).asin();
        let a = l + x.atan2(z * cb - y * sb);
        let k = (((90. - b.to_degrees()) * 32.) as usize).min(5759) * 11520
            + (((180. + a.to_degrees()).rem_euclid(360.) * 32.) as usize) % 11520;
        *v = ((map[k] as f64 - 80.) * 2.).clamp(0., 199.);
    }
    let mut used = 0;
    let mut counts = [0; 2];
    let mut widths = vec![];
    let mut shifts = vec![];
    let names = audit.member_names()?;
    for name in &names {
        let a = audit
            .group(name)?
            .dataset("lon_lat_deg")?
            .read_raw::<f64>()?;
        let (s, c) = a[1].to_radians().sin_cos();
        let dl = a[0].to_radians() - l;
        let x = (499.5 + 485. * c * dl.sin()).round() as i32;
        let y = (499.5 + 485. * (s * cb - c * sb * dl.cos())).round() as i32;
        let ok = verify.link_exists(name);
        if ok {
            used += 1;
            counts[usize::from(name.starts_with('S'))] += 1;
            let d = verify.dataset(name)?.read_raw::<f64>()?;
            widths.push(d[2]);
            shifts.push(d[3]);
        }
        let r = if ok { 7 } else { 3 };
        for j in -r..=r {
            for i in -r..=r {
                let d = i * i + j * j;
                if d <= r * r {
                    pixels[((y + j) * 1000 + x + i) as usize] = if d > (r - 2) * (r - 2) {
                        202.
                    } else if ok {
                        201.
                    } else {
                        200.
                    };
                }
            }
        }
    }
    widths.sort_by(f64::total_cmp);
    shifts.sort_by(f64::total_cmp);
    println!(
        "{used} {counts:?} width {:.3} shift {:.2}",
        widths[used / 2],
        shifts[used / 2]
    );
    let mut ax = Axes::new([-1., 1.], [-1., 1.], "", "");
    ax.show_y_axis = false;
    ax.show_x_axis = false;
    let mut p = Panel::new(Rect::new(3., 15., 174., 174.), ax);
    let x: Vec<_> = (0..=1000).map(|i| i as f64 / 500. - 1.).collect();
    p.pcolormesh(x.clone(), x, pixels, id)?;
    p.labels
        .push(Label::new("Jicamarca 6 m · Local autofocus", 90., 5.));
    p.labels.push(Label::new(
        format!(
            "Cyan marks {used} selected patch centres out of {} tested",
            names.len()
        ),
        90.,
        12.,
    ));
    f.panels.push(p);
    f.save("coverage21.png")?;
    f.save("coverage21.pdf")?;
    Ok(())
}
