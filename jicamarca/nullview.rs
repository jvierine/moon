fn blur(p: &[f32], w: usize, sx: f32, sy: f32, wrap: bool) -> Vec<f32> {
    let h = p.len() / w;
    let mut src = p.to_vec();
    for (axis, s) in [sx, sy].iter().enumerate() {
        let r = (3. * s).ceil() as isize;
        let kernel: Vec<_> = (-r..=r)
            .map(|d| (-0.5 * (d as f32 / s).powi(2)).exp())
            .collect();
        let mut dst = vec![0.; src.len()];
        for (i, v) in dst.iter_mut().enumerate() {
            let mut sum = 0.;
            let mut n = 0.;
            for (d, &a) in (-r..=r).zip(&kernel) {
                let j = if axis == 0 {
                    let x = (i % w) as isize + d;
                    if !wrap && !(0..w as isize).contains(&x) {
                        continue;
                    }
                    i - i % w + x.rem_euclid(w as isize) as usize
                } else {
                    let y = (i / w) as isize + d;
                    if !(0..h as isize).contains(&y) {
                        continue;
                    }
                    y as usize * w + i % w
                };
                let q = src[j];
                if q.is_finite() {
                    sum += a * q;
                    n += a
                }
            }
            *v = sum / n;
        }
        src = dst;
    }
    src
}
use rustplotlib::*;
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("nullfit.h5")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 245.,
        font_pt: 11.,
    });
    f.width_mm = 245.;
    f.height_mm = 230.;
    f.raster_dpi = 180.;
    let id = f.scale(Scale::new(
        [-8., 12.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let x: Vec<_> = (0..162).map(|i| (i as f64 - 80.5) * 1.5).collect();
    for (row, name) in ["Orientale", "Tycho","Maunder"].iter().enumerate() {
        let a = h.dataset(&format!("{name}/pol"))?.read_raw::<f32>()?;
let imgs:Vec<_>=a.chunks(161*161).map(|q|blur(q,161,1.1,1.1,false)).collect();
let mut s:Vec<_>=imgs[0].iter().copied().filter(|v|v.is_finite()).collect();
        s.sort_by(f32::total_cmp);
        let m=s[s.len()*2/3].max(0.0005);println!("{name} median {} p66 {} p90 {}",s[s.len()/2],m,s[s.len()*9/10]);
        for k in 0..3 {
            let mut ax = Axes::new(
                [-120., 120.],
                [-120., 120.],
                if row == 2 { "East (km)" } else { "" },
                format!("{name} · North (km)"),
            );
            ax.xticks = vec![-100., 0., 100.];
            ax.yticks = ax.xticks.clone();
            ax.show_y_axis = k == 0;
            let l = 21. + 67. * k as f64;
            let mut p = Panel::new(Rect::new(l, 12. + 70. * row as f64, 61., 61.), ax);
            p.pcolormesh(
                x.clone(),
                x.clone(),
imgs[[0,1,5][k]].iter().map(|v|10.*((*v/m)as f64).max(1e-6).log10()).collect::<Vec<_>>(),
                id,
            )?;
            if row == 0 {
                p.labels.push(Label::new(
                    ["Baseline","2 steps","32 steps"][k],
                    l + 30.5,
                    6.,
                ));
            }
            f.panels.push(p);
        }
    }
f.save("null.png")?;Ok(())}
