//! Native-resolution point-target responses from fft-patch-looks --chips output.
//!
//! chip-report PATCH_H5
//! For every chip and look: the peak within 1 km of the chip centre, the connected region above
//! half of that peak (8-connected flood fill), and its power-weighted second moments along the
//! look's range axis and cross-range (Doppler) axis, reported as equivalent uniform widths
//! sqrt(12 var). Also the look-to-look scatter of each peak position (range and Doppler) and
//! the widths in the all-look mean power.
use anyhow::{ensure, Result};
use lunar_sar::read_vec;

struct Resp {
    x: f64,
    y: f64,
    wr: f64,
    wd: f64,
}

fn response(c: &[f64], w: usize, fine: f64, rax: [f64; 2]) -> Option<Resp> {
    let mid = (w / 2) as i64;
    let lim = (1.0 / fine).round() as i64;
    let mut best = (f64::MIN, 0usize);
    for j in (mid - lim).max(0)..=(mid + lim).min(w as i64 - 1) {
        for i in (mid - lim).max(0)..=(mid + lim).min(w as i64 - 1) {
            let v = c[j as usize * w + i as usize];
            if v.is_finite() && v > best.0 {
                best = (v, j as usize * w + i as usize);
            }
        }
    }
    if best.0 <= 0. {
        return None;
    }
    let half = 0.5 * best.0;
    let mut seen = vec![false; w * w];
    let mut stack = vec![best.1];
    seen[best.1] = true;
    let (mut s, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0., 0., 0., 0., 0., 0.);
    while let Some(q) = stack.pop() {
        let (i, j) = ((q % w) as f64, (q / w) as f64);
        let v = c[q];
        s += v;
        sx += v * i;
        sy += v * j;
        sxx += v * i * i;
        syy += v * j * j;
        sxy += v * i * j;
        for dj in -1i64..=1 {
            for di in -1i64..=1 {
                let (ii, jj) = ((q % w) as i64 + di, (q / w) as i64 + dj);
                if (0..w as i64).contains(&ii) && (0..w as i64).contains(&jj) {
                    let k = jj as usize * w + ii as usize;
                    if !seen[k] && c[k].is_finite() && c[k] >= half {
                        seen[k] = true;
                        stack.push(k);
                    }
                }
            }
        }
    }
    let (mx, my) = (sx / s, sy / s);
    let (cxx, cyy, cxy) = (sxx / s - mx * mx, syy / s - my * my, sxy / s - mx * my);
    let dax = [-rax[1], rax[0]];
    let var = |u: [f64; 2]| (u[0] * u[0] * cxx + 2. * u[0] * u[1] * cxy + u[1] * u[1] * cyy).max(0.);
    Some(Resp {
        x: (mx - mid as f64) * fine,
        y: (my - mid as f64) * fine,
        wr: (12. * var(rax)).sqrt() * fine,
        wd: (12. * var(dax)).sqrt() * fine,
    })
}

fn median(v: &mut Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() == 2, "usage: chip-report PATCH_H5");
    let h = hdf5::File::open(&a[1])?;
    let ds = h.dataset("chip_fine_power")?;
    let sh = ds.shape();
    let (looks, nc, w) = (sh[0], sh[1], sh[2]);
    let p: Vec<f64> = ds.read_raw::<f32>()?.into_iter().map(|v| v as f64).collect();
    let fine = read_vec(&h, "chip_fine_spacing_km")?[0];
    let pos = read_vec(&h, "chip_east_north_km")?;
    let axis = read_vec(&h, "range_axis_east_north")?;
    let chip = |k: usize, c: usize| &p[((k * nc + c) * w * w)..((k * nc + c + 1) * w * w)];
    println!("look  median_width_range_m  median_width_doppler_m  chips");
    let mut per: Vec<Vec<Option<Resp>>> = Vec::new();
    for k in 0..looks {
        let rax = [axis[2 * k], axis[2 * k + 1]];
        let r: Vec<Option<Resp>> = (0..nc).map(|c| response(chip(k, c), w, fine, rax)).collect();
        let mut wr: Vec<f64> = r.iter().flatten().map(|x| x.wr * 1e3).collect();
        let mut wd: Vec<f64> = r.iter().flatten().map(|x| x.wd * 1e3).collect();
        println!("{:4}  {:20.0}  {:22.0}  {}", k + 1, median(&mut wr), median(&mut wd), wr.len());
        per.push(r);
    }
    println!("chip  east_km  north_km  jitter_range_m  jitter_doppler_m  mean_width_range_m  mean_width_doppler_m");
    let rax0 = [axis[2 * (looks / 2)], axis[2 * (looks / 2) + 1]];
    let dax0 = [-rax0[1], rax0[0]];
    let (mut jr_all, mut jd_all, mut mr_all, mut md_all) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for c in 0..nc {
        let pts: Vec<(f64, f64)> = (0..looks).filter_map(|k| per[k][c].as_ref().map(|r| (r.x, r.y))).collect();
        let n = pts.len() as f64;
        let (mx, my) = (pts.iter().map(|p| p.0).sum::<f64>() / n, pts.iter().map(|p| p.1).sum::<f64>() / n);
        let rms = |u: [f64; 2]| (pts.iter().map(|p| ((p.0 - mx) * u[0] + (p.1 - my) * u[1]).powi(2)).sum::<f64>() / n).sqrt() * 1e3;
        let mean: Vec<f64> = (0..w * w).map(|q| (0..looks).map(|k| chip(k, c)[q]).sum::<f64>() / looks as f64).collect();
        let m = response(&mean, w, fine, rax0);
        let (jr, jd) = (rms(rax0), rms(dax0));
        let (mr, md) = m.map(|r| (r.wr * 1e3, r.wd * 1e3)).unwrap_or((f64::NAN, f64::NAN));
        println!("{:4}  {:7.2}  {:8.2}  {:14.0}  {:16.0}  {:18.0}  {:20.0}", c + 1, pos[2 * c], pos[2 * c + 1], jr, jd, mr, md);
        jr_all.push(jr);
        jd_all.push(jd);
        mr_all.push(mr);
        md_all.push(md);
    }
    println!(
        "medians: jitter range {:.0} m, jitter Doppler {:.0} m; all-look mean width range {:.0} m, Doppler {:.0} m",
        median(&mut jr_all), median(&mut jd_all), median(&mut mr_all), median(&mut md_all)
    );
    Ok(())
}
