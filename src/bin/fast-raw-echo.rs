//! Stream the FAST IQmtr MAT v5 recordings to typed chunks, then correlate
//! continuous raw voltage with the transmitted chirp. UTC and absolute gate
//! delays are taken from the surveyed experiment timing product.
use anyhow::{bail, ensure, Context, Result};
use flate2::read::ZlibDecoder;
use hdf5::File;
use lunar_sar::{read_vec, save_vec, text};
use ndarray::{ArrayView2, ArrayView3};
use num_complex::Complex32 as C;
use rustfft::FftPlanner;
use std::{
    fs,
    io::{BufReader, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};
const N: usize = 22500;
const G: usize = 4800;
const H: usize = 750;
const FS: f64 = 375000.;
const PRI: f64 = 0.06;
const BATCH: usize = 24;
fn tag(r: &mut impl Read) -> Result<(u32, usize)> {
    let mut b = [0; 8];
    r.read_exact(&mut b)?;
    Ok((
        u32::from_le_bytes(b[..4].try_into()?),
        u32::from_le_bytes(b[4..].try_into()?) as usize,
    ))
}
fn field(r: &mut impl Read, ty: u32) -> Result<Vec<u8>> {
    let (t, n) = tag(r)?;
    ensure!(t == ty && n <= 256, "unexpected MATLAB metadata ({t}, {n})");
    let mut b = vec![0; n.next_multiple_of(8)];
    r.read_exact(&mut b)?;
    b.truncate(n);
    Ok(b)
}
fn word(b: &[u8]) -> u32 {
    u32::from_le_bytes(b.try_into().unwrap())
}
fn unpack(input: &Path, out: &File) -> Result<()> {
    let mut f = BufReader::new(fs::File::open(input)?);
    let end = f.get_ref().metadata()?.len();
    let mut header = [0; 128];
    f.read_exact(&mut header)?;
    ensure!(&header[126..] == b"IM");
    while f.stream_position()? < end {
        let (t, n) = tag(&mut f)?;
        ensure!(t == 15, "expected zlib-compressed MAT array");
        let next = f.stream_position()? + n as u64;
        let mut z = ZlibDecoder::new((&mut f).take(n as u64));
        ensure!(tag(&mut z)?.0 == 14);
        let flags = field(&mut z, 6)?;
        let dim = field(&mut z, 5)?;
        ensure!(dim.len() == 8);
        let name = String::from_utf8(field(&mut z, 1)?)?;
        let (ns, rows) = (word(&dim[..4]) as usize, word(&dim[4..]) as usize);
        if name == "time_code" {
            ensure!(ns == 1 && tag(&mut z)? == (9, rows * 8));
            let mut b = vec![0; rows * 8];
            z.read_exact(&mut b)?;
            let time: Vec<_> = b
                .chunks_exact(8)
                .map(|v| f64::from_le_bytes(v.try_into().unwrap()))
                .collect();
            save_vec(out, "time_code", &time)?;
        } else if let Some(pol) = match name.as_str() {
            "IQmtr_left" => Some("oc"),
            "IQmtr_right" => Some("sc"),
            _ => None,
        } {
            ensure!(ns == N && rows > 0 && word(&flags[..4]) & 0x800 != 0);
            let ds = out
                .new_dataset::<f32>()
                .shape((2, rows, N))
                .chunk((1, 1, N))
                .create(pol)?;
            let mut bytes = vec![0; BATCH * N * 8];
            for plane in 0..2 {
                ensure!(
                    tag(&mut z)? == (9, rows * N * 8),
                    "unexpected FAST voltage type"
                );
                for a in (0..rows).step_by(BATCH) {
                    let b = (a + BATCH).min(rows);
                    let bytes = &mut bytes[..(b - a) * N * 8];
                    z.read_exact(bytes)?;
                    let v: Vec<_> = bytes
                        .chunks_exact(8)
                        .map(|w| f64::from_le_bytes(w.try_into().unwrap()) as f32)
                        .collect();
                    ds.write_slice(ArrayView2::from_shape((b - a, N), &v)?, (plane, a..b, ..))?;
                }
            }
            let mut tail = [0];
            ensure!(z.read(&mut tail)? == 0, "extra complex array data");
        }
        f.seek(SeekFrom::Start(next))?;
    }
    let rows = out.dataset("time_code")?.size();
    for pol in ["oc", "sc"] {
        ensure!(out.dataset(pol)?.shape() == [2, rows, N]);
    }
    Ok(())
}
fn rawfile(dir: &Path, i: usize) -> PathBuf {
    dir.join(format!("raw-{i:04}.h5"))
}
struct Part {
    h: File,
    tc: Vec<f64>,
}
impl Part {
    fn load(p: &Path) -> Result<Self> {
        let h = File::open(p)?;
        let tc = read_vec(&h, "time_code")?;
        ensure!(!tc.is_empty() && tc.windows(2).all(|w| w[1] > w[0]));
        Ok(Self { h, tc })
    }
    fn read(&self, pol: &str, a: usize, b: usize) -> Result<Vec<C>> {
        let ds = self.h.dataset(pol)?;
        let v = ds.read_slice::<f32, _, ndarray::Ix3>((.., a..b, ..))?;
        let n = (b - a) * N;
        let flat = v.as_slice().context("raw HDF5 strides")?;
        Ok((0..n).map(|i| C::new(flat[i], flat[n + i])).collect())
    }
}
fn replica(nfft: usize) -> Vec<C> {
    let mut v = vec![C::default(); nfft];
    for (i, z) in v[..H].iter_mut().enumerate() {
        let t = i as f64 / FS - 0.001;
        *z = C::from_polar(1., (-std::f64::consts::PI * 300000. / 0.002 * t * t) as f32);
    }
    v
}
fn decode(
    dir: &Path,
    index: usize,
    last: usize,
    old: &Path,
    model: &Path,
    day: &str,
    off_echo: bool,
    out: &File,
) -> Result<()> {
    ensure!(index <= last);
    let cur = Part::load(&rawfile(dir, index))?;
    let rows = cur.tc.len();
    let prev = if index > 0 {
        Some(Part::load(&rawfile(dir, index - 1))?)
    } else {
        None
    };
    let next = if index < last {
        Some(Part::load(&rawfile(dir, index + 1))?)
    } else {
        None
    };
    let old = File::open(old)?;
    let utc = read_vec(&old, "utc_s")?;
    let gate = read_vec(&old, "gate_delay_s")?;
    ensure!(rows == utc.len() && rows == gate.len());
    let epoch = chrono::NaiveDate::parse_from_str(day, "%Y%m%d")?
        .and_hms_opt(0, 0, 0)
        .unwrap()
        .and_utc()
        .timestamp() as f64
        - 28800.;
    ensure!(
        utc.iter()
            .zip(&cur.tc)
            .all(|(u, t)| (u - epoch - t).abs() < 2e-6),
        "wrong source file or clock"
    );
    let model = File::open(model)?.group(day)?;
    let get = |k: &str| -> Result<f64> { Ok(model.dataset(k)?.read_scalar()?) };
    let (off, drift, t0) = (
        get("offset_samples")?,
        get("drift_samples_per_hour")?,
        get("t0_utc_s")?,
    );
    let mut starts = Vec::new();
    for (&u, &d) in utc.iter().zip(&gate) {
        let s = (d.rem_euclid(PRI) * FS + off + drift * (u - t0) / 3600. + 200.)
            .rem_euclid(N as f64)
            - 200.;
        ensure!(
            (s - s.round()).abs() < 0.001,
            "gate disagrees with clock model by {} samples",
            s - s.round()
        );
        starts.push(s.round() as isize);
    }
    let mut valid = vec![1i8; rows];
    let mut clock = Vec::with_capacity(rows + 3);
    clock.push(
        prev.as_ref()
            .and_then(|p| p.tc.last().copied())
            .unwrap_or(f64::NAN),
    );
    clock.extend(&cur.tc);
    for j in 0..2 {
        clock.push(
            next.as_ref()
                .and_then(|p| p.tc.get(j).copied())
                .unwrap_or(f64::NAN),
        );
    }
    let fftlen = 8192;
    let mut planner = FftPlanner::new();
    let fft = planner.plan_fft_forward(fftlen);
    let ifft = planner.plan_fft_inverse(fftlen);
    let mut h = replica(fftlen);
    fft.process(&mut h);
    for z in &mut h {
        *z = z.conj() / fftlen as f32;
    }
    save_vec(out, "utc_s", &utc)?;
    save_vec(out, "gate_delay_s", &gate)?;
    save_vec(out, "sample_rate_hz", &[FS])?;
    save_vec(
        out,
        "raw_gate_offset_samples",
        &[if off_echo { 6500. } else { 0. }],
    )?;
    text(
        out,
        "gate_kind",
        if off_echo {
            "Off-echo control, processed with the on-Moon geometry"
        } else {
            "Lunar echo"
        },
    )?;
    for pol in ["oc", "sc"] {
        let mut pre = vec![C::default(); N];
        if let Some(p) = &prev {
            pre = p.read(pol, p.tc.len() - 1, p.tc.len())?;
        }
        let mut post = vec![C::default(); 2 * N];
        if let Some(p) = &next {
            let n = 2.min(p.tc.len());
            post[..n * N].copy_from_slice(&p.read(pol, 0, n)?);
        }
        let ds = out
            .new_dataset::<f32>()
            .shape((rows, G, 2))
            .chunk((1, G, 2))
            .create(format!("{pol}_echo").as_str())?;
        let mut buf = vec![C::default(); fftlen];
        let mut noise = vec![f64::NAN; rows];
        for a in (0..rows).step_by(BATCH) {
            let b = rows.min(a + BATCH);
            let lo = a.saturating_sub(1);
            let hi = rows.min(b + 2);
            let mut stream = Vec::new();
            if lo == 0 {
                stream.extend_from_slice(&pre);
            }
            let base = (lo as isize - if lo == 0 { 1 } else { 0 }) * N as isize;
            stream.extend(cur.read(pol, lo, hi)?);
            if hi == rows {
                stream.extend_from_slice(&post);
            }
            let mut output = vec![0.; (b - a) * G * 2];
            for i in a..b {
                let start = (i * N) as isize + starts[i] + if off_echo { 6500 } else { 0 };
                let at = (start - base) as usize;
                let supported = |start: isize, count: usize| {
                    let lo = start.div_euclid(N as isize) + 1;
                    let hi = (start + count as isize - 1).div_euclid(N as isize) + 1;
                    let lo = lo.min(i as isize + 1) as usize;
                    let hi = hi.max(i as isize + 1) as usize;
                    clock[lo..=hi].iter().all(|t| t.is_finite())
                        && clock[lo..=hi]
                            .windows(2)
                            .all(|w| (w[1] - w[0] - PRI).abs() < 1e-5)
                };
                if !supported(start, G + H - 1) {
                    valid[i] = 0;
                    continue;
                }
                buf.fill(C::default());
                buf[..G + H - 1].copy_from_slice(&stream[at..at + G + H - 1]);
                fft.process(&mut buf);
                for (z, k) in buf.iter_mut().zip(&h) {
                    *z *= k;
                }
                ifft.process(&mut buf);
                for (z, v) in buf
                    .iter()
                    .zip(output[(i - a) * G * 2..(i + 1 - a) * G * 2].chunks_exact_mut(2))
                {
                    v.copy_from_slice(&[z.re, z.im]);
                }
                // Off-echo noise is diagnostic only; it never weights a voltage.
                let skip = G + 1000;
                let count = 4096;
                if supported(start + skip as isize, count + H - 1) {
                    buf.fill(C::default());
                    buf[..count + H - 1]
                        .copy_from_slice(&stream[at + skip..at + skip + count + H - 1]);
                    fft.process(&mut buf);
                    for (z, k) in buf.iter_mut().zip(&h) {
                        *z *= k;
                    }
                    ifft.process(&mut buf);
                    let mut p: Vec<_> = buf[..count].iter().map(|z| z.norm_sqr()).collect();
                    noise[i] = *p.select_nth_unstable_by(count / 2, f32::total_cmp).1 as f64
                        / std::f64::consts::LN_2;
                }
            }
            ds.write_slice(
                ArrayView3::from_shape((b - a, G, 2), &output)?,
                (a..b, .., ..),
            )?;
        }
        save_vec(out, &format!("{pol}_noise_power"), &noise)?;
    }
    out.new_dataset_builder()
        .with_data(&valid)
        .create("valid")?;
    text(out,"compression","Continuous 2 ms, 300 kHz downchirp correlation, sample k is pulse leading edge. No slow-time mean subtraction, per-pulse amplitude normalization or circular frame wrap.")?;
    println!(
        "{} / {rows} supported pulses",
        valid.iter().filter(|v| **v == 1).count()
    );
    Ok(())
}
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        (a.len() == 4 && a[1] == "unpack")
            || (a.len() == 9 && matches!(a[1].as_str(), "decode" | "off-echo")),
        "unpack MAT RAW_H5 | decode|off-echo RAW_DIR INDEX LAST OLD_GATE_H5 DELAY_MODEL DAY OUT_H5"
    );
    let dst = Path::new(a.last().unwrap());
    ensure!(!dst.exists(), "{} exists", dst.display());
    let tmp = dst.with_extension(format!("{}.partial", std::process::id()));
    let h = File::create_excl(&tmp)?;
    let res = match a[1].as_str() {
        "unpack" => unpack(a[2].as_ref(), &h),
        "decode" | "off-echo" => decode(
            a[2].as_ref(),
            a[3].parse()?,
            a[4].parse()?,
            a[5].as_ref(),
            a[6].as_ref(),
            &a[7],
            a[1] == "off-echo",
            &h,
        ),
        _ => bail!("unknown mode"),
    };
    if let Err(e) = res {
        drop(h);
        fs::remove_file(tmp)?;
        return Err(e);
    }
    h.close()?;
    fs::hard_link(&tmp, dst)?;
    fs::remove_file(tmp)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    // A zero-Doppler echo repeats at a fixed fast-time sample. Put the raw
    // chirp across the file boundary and change its amplitude on the next
    // pulse, so a circular per-frame filter also fails this test.
    #[test]
    fn recovers_continuous_echo_and_preserves_slow_time() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("fast-continuous-{}", std::process::id()));
        fs::create_dir_all(&dir)?;
        let date = chrono::NaiveDate::from_ymd_opt(2022, 10, 18)
            .unwrap()
            .and_hms_opt(0, 0, 0)
            .unwrap()
            .and_utc()
            .timestamp() as f64
            - 28800.;
        let times: Vec<_> = (0..6).map(|i| date + 100.0 + i as f64 * PRI).collect();
        let offset = N - 180;
        let mut stream = vec![C::default(); 6 * N];
        let chirp = replica(H);
        for i in 0..5 {
            for (k, z) in chirp.iter().enumerate() {
                stream[i * N + offset + k] = *z * (1. + i as f32);
            }
        }
        for i in 0..3 {
            let raw = File::create(rawfile(&dir, i))?;
            save_vec(
                &raw,
                "time_code",
                &times[2 * i..2 * i + 2]
                    .iter()
                    .map(|u| u - date)
                    .collect::<Vec<_>>(),
            )?;
            for (pol, factor) in [("oc", 1.), ("sc", 0.5)] {
                let block = &stream[i * 2 * N..(i + 1) * 2 * N];
                let data: Vec<_> = block
                    .iter()
                    .map(|z| factor * z.re)
                    .chain(block.iter().map(|z| factor * z.im))
                    .collect();
                raw.new_dataset::<f32>()
                    .shape((2, 2, N))
                    .create(pol)?
                    .write_raw(&data)?;
            }
        }
        let model = File::create(dir.join("model.h5"))?;
        let g = model.create_group("20221018")?;
        for (k, v) in [
            ("t0_utc_s", date),
            ("offset_samples", 0.),
            ("drift_samples_per_hour", 0.),
        ] {
            g.new_dataset::<f64>()
                .shape(())
                .create(k)?
                .write_scalar(&v)?;
        }
        let old = File::create(dir.join("old.h5"))?;
        save_vec(&old, "utc_s", &times[2..4])?;
        let gate = 40. * PRI + (offset - 200) as f64 / FS;
        save_vec(&old, "gate_delay_s", &[gate, gate])?;
        let out = File::create(dir.join("out.h5"))?;
        decode(
            &dir,
            1,
            2,
            &dir.join("old.h5"),
            &dir.join("model.h5"),
            "20221018",
            false,
            &out,
        )?;
        assert_eq!(out.dataset("valid")?.read_raw::<i8>()?, [1, 1]);
        for (pol, factor) in [("oc", 1.), ("sc", 0.5)] {
            let v = out.dataset(&format!("{pol}_echo"))?.read_raw::<f32>()?;
            for i in 0..2 {
                let j = 2 * (i * G + 200);
                let expected = factor * (i + 3) as f32 * H as f32;
                assert!(
                    (v[j] - expected).abs() < 0.01 && v[j + 1].abs() < 0.01,
                    "{pol}: {} vs {expected}",
                    v[j]
                );
            }
        }
        let control = File::create(dir.join("control.h5"))?;
        decode(
            &dir,
            1,
            2,
            &dir.join("old.h5"),
            &dir.join("model.h5"),
            "20221018",
            true,
            &control,
        )?;
        assert_eq!(control.dataset("valid")?.read_raw::<i8>()?, [1, 1]);
        assert!(control
            .dataset("oc_echo")?
            .read_raw::<f32>()?
            .iter()
            .all(|z| z.abs() < 1e-4));
        drop(control);
        drop(out);
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
