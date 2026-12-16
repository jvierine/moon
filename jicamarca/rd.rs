use rustfft::{num_complex::Complex32 as C, FftPlanner};
use rustplotlib::*;
use std::f64::consts::TAU;
const R: f64 = 1737.4;
const W: f64 = 299792.458 / 49.92e6;
const DR: f64 = 1.49896229;
const G: usize = 1536;
const N: usize = 5600;
const K: usize = 1024;
const H: usize = 220;
const DT: f64 = 0.312;
const DF: f64 = 1. / (DT * K as f64);
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let h = hdf5::File::open("tracked.h5")?;
    let read = |s: &str| h.dataset(s).unwrap().read_raw::<f64>().unwrap();
    let t = read("utc");
    let r = read("r_km");
    let l = read("lon_deg");
    let b = read("lat_deg");
    let phase = read("phase_rad");
    let a = h.dataset("pol")?.read_raw::<f32>()?;
    let v: Vec<C> = a.chunks_exact(2).map(|q| C::new(q[0], q[1])).collect();
    let out = hdf5::File::create("rd.h5")?;
    let mut f = Figure::new(IntendedUse::Custom {
        width_mm: 264.,
        font_pt: 11.,
    });
    f.width_mm = 264.;
    f.height_mm = 190.;
    f.raster_dpi = 190.;
    let id = f.scale(Scale::new(
        [-2., 24.],
        Normalization::Linear,
        ColorMap::listed((0..256).map(|i| [i as f64 / 255.; 3]).collect())?,
    )?);
    let fft = FftPlanner::new().plan_fft_forward(K);
    let stamp = |u: f64| {
        let s = (u.round() as i64).rem_euclid(86400);
        format!("{:02}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60)
    };
    let mut diag = vec![];
    for (idx, start) in (0..=N - K).step_by(128).enumerate() {
        let mid = start + K / 2;
        let rate = |u: &[f64]| (u[mid + 1] - u[mid - 1]) / (2. * DT);
        let omega = (rate(&l) * b[mid].to_radians().cos())
            .hypot(rate(&b))
            .to_radians();
        let depth = |g: f64| (g - 222.) * DR;
        let edge = |g: f64| {
            let d = r[mid] - R + depth(g);
            let z = (r[mid] * r[mid] + R * R - d * d) / (2. * r[mid] * R);
            let fc = -2. * rate(&r) * ((r[mid] - R * z) / d - 1.) / W;
            let half = 2. * R * omega * (1. - z * z).max(0.).sqrt() * r[mid] / d / W;
            (fc, half)
        };
        let mut img = vec![0.; 2 * H * G];
        let mut buf = vec![C::default(); K];
        let mut lead = vec![0.; G];
        for g in 190..1490 {
            for k in 0..2 {
                for (j, x) in buf.iter_mut().enumerate() {
                    *x = v[(k * N + start + j) * G + g]
                        * (0.5 - 0.5 * (TAU * j as f64 / K as f64).cos()) as f32;
                }
                fft.process(&mut buf);
                for i in 0..2 * H {
                    let p = buf[(i + K - H) % K].norm_sqr() as f64;
                    img[g * 2 * H + i] += p;
                    lead[g] += p;
                }
            }
        }
        let bg = lead[1440..1480].iter().sum::<f64>() / 40.;
        let gate = (198..245).max_by(|&i,&j| (lead[i]-lead[i-1]).total_cmp(&(lead[j]-lead[j-1]))).unwrap();
        let mut offsets = vec![];
        let mut snr = 0.;
        for sign in [-1., 1.] {
            let mut score = [0.; 17];
            for g in 300..1150 {
                let (fc, half) = edge(g as f64);
                for (j, s) in score.iter_mut().enumerate() {
                    let x = H as f64 + (fc + sign * half) / DF + j as f64 - 8.;
                    let m = x.floor() as usize;
                    let a = &img[g * 2 * H..];
                    *s += (a[m] * (1. - x.fract()) + a[m + 1] * x.fract()) / lead[g];
                }
            }
            let power=score; for j in 1..16 {score[j]=sign*(power[j-1]-power[j+1]);} score[0]=0.;score[16]=0.;let best = (1..16)
                .max_by(|&i, &j| score[i].total_cmp(&score[j]))
                .unwrap();
            let d = 0.5 * (score[best - 1] - score[best + 1])
                / (score[best - 1] + score[best + 1] - 2. * score[best]);
            offsets.push((best as f64 - 8. + d.clamp(-0.5, 0.5)) * DF * 1e3);
            snr += power.iter().copied().fold(0.,f64::max) / (power[0] + power[16]);
        }
        let center = 0.5 * (offsets[0] + offsets[1]);
        let before = (phase[mid + 128] - phase[mid - 128]) / (256. * DT * TAU) * 1000.;
        println!(
            "{} {} gate {} edge mHz {:.2?} mid {:.2} ratio {:.1}",
            idx,
            stamp(t[mid]),
            gate,
            offsets,
            center,
            snr
        );
        diag.extend([
            t[mid],
            gate as f64,
            offsets[0],
            offsets[1],
            center,
            snr,
            before,
        ]);
        let Some(col) = [2usize, 14, 25].iter().position(|&m| m == idx) else {
            continue;
        };
        let mut data = vec![];
        for g in (200..1440).step_by(2) {
            for i in 0..2 * H {
                data.push(
                    10. * ((img[g * 2 * H + i] + img[(g + 1) * 2 * H + i]) * H as f64 / bg)
                        .max(1e-10)
                        .log10(),
                );
            }
        }
        out.new_dataset::<f64>()
            .shape([620, 2 * H])
            .create(format!("look{col}").as_str())?
            .write_raw(&data)?;
        let x: Vec<_> = (0..=2 * H)
            .map(|i| (i as f64 - H as f64 - 0.5) * DF)
            .collect();
        let y: Vec<_> = (0..=620).map(|i| depth(199.5 + 2. * i as f64)).collect();
        let mut ax = Axes::new(
            [x[0], x[2 * H]],
            [y[0], y[620]],
            "Doppler (Hz)",
            if col == 0 { "Range depth (km)" } else { "" },
        );
        ax.xticks = vec![-0.5, 0., 0.5];
        ax.yticks = vec![0., 400., 800., 1200., 1600.];
        ax.show_y_axis = col == 0;
        let left = 22. + 72. * col as f64;
        let mut p = Panel::new(Rect::new(left, 19., 67., 97.), ax);
        p.pcolormesh(x, y, data, id)?;
        let mut line = vec![];
        for sign in [-1., 1.] {
            for j in 0..=1150 {
                let g = 222.
                    + if sign < 0. {
                        1150. - j as f64
                    } else {
                        j as f64
                    };
                let (fc, half) = edge(g);
                line.push([fc + sign * half, depth(g)])
            }
        }
        p.plot(line, "");
        p.legend = None;
        p.labels.push(Label::new(
            format!("{} – {}", stamp(t[start]), stamp(t[start + K - 1])),
            left + 33.5,
            14.,
        ));
        f.panels.push(p);
    }
    out.new_dataset::<f64>()
        .shape([diag.len() / 7, 7])
        .create("diagnostics")?
        .write_raw(&diag)?;
    f.colorbars.push(Colorbar::new(
        Rect::new(238., 19., 3., 97.),
        id,
        "Power / noise (dB)",
        vec![0., 6., 12., 18., 24.],
    ));
    let mut ax = Axes::new(
        [-1., 24.],
        [-26.,26.],
        "Minutes after 00:00 UTC",
        "Offset (mHz)",
    );
    ax.xticks = (0..=6).map(|i| i as f64 * 4.).collect();
    ax.yticks = vec![-20.,-10.,0.,10.,20.];
    let mut p = Panel::new(Rect::new(22., 142., 211., 33.), ax);
    for (i, n) in [(2, "Negative edge"), (3, "Positive edge")] {
        p.plot(
            diag.chunks(7)
                .filter(|a| a[5] > 1.8)
                .map(|a| [(a[0] - 1445472000.) / 60., a[i]])
                .collect::<Vec<_>>(),
            n,
        );
    }
    if let Some(l) = p.legend.as_mut() {
        l.position = LegendPosition::OutsideAboveCenter;
    }
    p.labels.push(Label::new(
        "Jicamarca · 21–22 Oct 2015 UTC · Pol and lunar boundary",
        128.,
        6.,
    ));
    f.panels.push(p);
    f.save("rd.png")?;
    f.save("rd.pdf")?;
    Ok(())
}
