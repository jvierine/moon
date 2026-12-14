pub mod fast_time;
use anyhow::{bail, ensure, Result};
use chrono::{NaiveDate, TimeZone, Utc};
use num_complex::Complex64 as C;
use serde::{Deserialize, Serialize};
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom},
    path::Path,
};
pub const LIGHT: f64 = 299792.458;
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Header {
    pub utc: f64,
    pub ns: usize,
    pub fs: f64,
    pub wave: u8,
    pub bw: u8,
    pub freq: f64,
    pub front_us: f64,
    pub ipp_us: f64,
    pub pulse_us: f64,
    pub az: f64,
    pub el: f64,
    pub code_us: f64,
}
impl Header {
    pub fn parse(b: &[u8]) -> Result<Self> {
        ensure!(b.len() == 1024, "header length");
        let u = |i| u16::from_le_bytes([b[i], b[i + 1]]);
        let w = |i| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
        ensure!(w(0) == 0xaaaa5555 && w(1020) == 0xaa5555aa, "sentinels");
        ensure!(b[764] == 1, "unsupported beam count");
        let date = NaiveDate::from_ymd_opt(2000 + b[13] as i32, b[12] as u32, b[15] as u32)
            .ok_or_else(|| anyhow::anyhow!("date"))?;
        let dt = date
            .and_hms_opt(b[14] as u32, b[17] as u32, b[16] as u32)
            .ok_or_else(|| anyhow::anyhow!("clock"))?;
        let rates = [4e6, 1e5, 2e5, 4e5, 20e6, 16e6];
        let code = (b[36] & 15) as usize;
        ensure!(code < rates.len(), "sample rate");
        let ns = w(768) as usize;
        ensure!(
            (1..=2000000).contains(&ns) && u(18) < 40000,
            "sample count/ticks"
        );
        ensure!(u(980) > 0 && u(988) > 0 && u(988) < u(980), "pulse timing");
        Ok(Self {
            utc: dt.and_utc().timestamp() as f64 - 28800. + u(18) as f64 * 25e-6,
            ns,
            fs: rates[code],
            wave: b[36] >> 4,
            bw: b[37] >> 4,
            freq: (430. + b[32] as f64 * 0.2) * 1e6,
            front_us: u(766) as f64,
            ipp_us: u(980) as f64,
            pulse_us: u(988) as f64,
            az: u(856) as f64 * 360. / 65536.,
            el: u(858) as f64 * 360. / 65536.,
            code_us: u(668) as f64,
        })
    }
    pub fn bandwidth(&self) -> Result<f64> {
        Ok(match self.bw {
            0 => 5e4,
            1 => 4e6,
            2 => 1e5,
            3 => 3e5,
            4 => 20e6,
            5 => 16e6,
            10 => 1e6,
            _ => bail!("unsupported bandwidth"),
        })
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Entry {
    pub path: String,
    pub bytes: u64,
    pub first: Header,
    pub last: Header,
}
pub fn find_header(f: &mut File, offset: u64) -> Result<(u64, Header)> {
    let size = f.metadata()?.len();
    let offset = offset.min(size.saturating_sub(1024));
    f.seek(SeekFrom::Start(offset))?;
    let mut b = vec![0; ((size - offset).min(2 * 1024 * 1024)) as usize];
    f.read_exact(&mut b)?;
    for i in 0..b.len().saturating_sub(1023) {
        if b[i..i + 4] == [0x55, 0x55, 0xaa, 0xaa] {
            if let Ok(h) = Header::parse(&b[i..i + 1024]) {
                return Ok((offset + i as u64, h));
            }
        }
    }
    bail!("no valid header near byte {offset}")
}
pub fn next_header(f: &mut File) -> Result<Option<(Header, u64)>> {
    let pos = f.stream_position()?;
    if pos + 1024 > f.metadata()?.len() {
        return Ok(None);
    }
    let mut b = vec![0; 2048.min((f.metadata()?.len() - pos) as usize)];
    f.read_exact(&mut b)?;
    for i in 0..=b.len() - 1024 {
        if b[i..i + 4] == [0x55, 0x55, 0xaa, 0xaa] {
            if let Ok(h) = Header::parse(&b[i..i + 1024]) {
                let data = pos + i as u64 + 1024;
                f.seek(SeekFrom::Start(data))?;
                return Ok(Some((h, data)));
            }
        }
    }
    let (p, h) = find_header(f, pos + 4)?;
    f.seek(SeekFrom::Start(p + 1024))?;
    Ok(Some((h, p + 1024)))
}
pub fn read_iq(f: &mut File, h: &Header) -> Result<Vec<C>> {
    let mut data = vec![0; h.ns * 8];
    f.read_exact(&mut data)?;
    let x = data
        .chunks_exact(8)
        .map(|b| {
            C::new(
                i32::from_le_bytes(b[4..8].try_into().unwrap()) as f64,
                i32::from_le_bytes(b[0..4].try_into().unwrap()) as f64,
            )
        })
        .collect();
    Ok(x)
}
pub fn next_frame(f: &mut File) -> Result<Option<(Header, Vec<C>)>> {
    let Some((h, _)) = next_header(f)? else {
        return Ok(None);
    };
    if f.stream_position()? + 8 * h.ns as u64 > f.metadata()?.len() {
        return Ok(None);
    }
    let x = read_iq(f, &h)?;
    Ok(Some((h, x)))
}
pub fn locate(f: &mut File, target: f64) -> Result<u64> {
    let size = f.metadata()?.len();
    let (mut lo, mut hi) = (0, size.saturating_sub(1024));
    let mut best = 0;
    for _ in 0..26 {
        let (p, h) = find_header(f, (lo + hi) / 2)?;
        best = p;
        if (h.utc - target).abs() < 0.15 {
            break;
        }
        if h.utc < target {
            lo = p + 1024 + 8 * h.ns as u64;
        } else {
            hi = p.saturating_sub(2 * 1024 * 1024).max(lo);
        }
        if hi < lo + 2 * 1024 * 1024 {
            break;
        }
    }
    Ok(best)
}
pub fn inventory(root: &Path) -> Result<Vec<Entry>> {
    let mut out = vec![];
    for e in std::fs::read_dir(root)? {
        let p = e?.path();
        if !p.is_file() {
            continue;
        }
        let mut f = File::open(&p)?;
        let bytes = f.metadata()?.len();
        let (_, first) = find_header(&mut f, 0)?;
        let start = bytes.saturating_sub(4 * 1024 * 1024);
        f.seek(SeekFrom::Start(start))?;
        let mut b = vec![];
        f.read_to_end(&mut b)?;
        let mut last = None;
        for i in 0..b.len().saturating_sub(1023) {
            if b[i..i + 4] == [0x55, 0x55, 0xaa, 0xaa] {
                if let Ok(h) = Header::parse(&b[i..i + 1024]) {
                    last = Some(h)
                }
            }
        }
        out.push(Entry {
            path: p.to_string_lossy().into(),
            bytes,
            first,
            last: last.ok_or_else(|| anyhow::anyhow!("no tail header"))?,
        });
    }
    out.sort_by(|a, b| a.first.utc.total_cmp(&b.first.utc));
    Ok(out)
}
pub fn save_vec(f: &hdf5::File, name: &str, x: &[f64]) -> Result<()> {
    f.new_dataset_builder().with_data(x).create(name)?;
    Ok(())
}
pub fn text(f: &hdf5::File, name: &str, s: &str) -> Result<()> {
    let v: hdf5::types::VarLenUnicode = s.parse()?;
    f.new_attr::<hdf5::types::VarLenUnicode>()
        .create(name)?
        .write_scalar(&v)?;
    Ok(())
}
pub fn read_vec(f: &hdf5::File, k: &str) -> Result<Vec<f64>> {
    Ok(f.dataset(k)?.read_raw::<f64>()?)
}
/// Sorted UTC times (s) of interference-masked pulses from a pulse-mask product.
pub fn read_pulse_mask(path: &std::path::Path) -> Result<Vec<f64>> {
    let mut t = read_vec(&hdf5::File::open(path)?, "masked_utc_s")?;
    t.sort_by(f64::total_cmp);
    Ok(t)
}
/// Whether the pulse at `utc` is in the sorted masked list (matched within 1 microsecond).
pub fn is_masked(mask: &[f64], utc: f64) -> bool {
    let k = mask.partition_point(|&m| m < utc - 1e-6);
    k < mask.len() && mask[k] <= utc + 1e-6
}
/// Radar experiment layout of a product root, read from its sector-states.h5. Roots made before
/// these datasets existed are the 27 November 2026 4 MHz experiment, whose values are the defaults.
#[derive(Clone, Debug)]
pub struct Experiment {
    /// UTC (s) of the first pulse; geometry blocks of 600 s start here.
    pub epoch: f64,
    /// Length (s) covered by the geometry blocks.
    pub span_s: f64,
    pub carrier_hz: f64,
    pub sample_rate_hz: f64,
    pub ipp_s: f64,
    /// Decoded echo directory relative to the root, holding rank-NNN.h5 shards.
    pub echo_dir: String,
    pub echo_shards: usize,
}
impl Experiment {
    pub fn open(root: &std::path::Path) -> Result<Self> {
        let h = hdf5::File::open(root.join("sector-states.h5"))?;
        let one = |k: &str| -> Result<Option<f64>> { if h.link_exists(k) { Ok(Some(read_vec(&h, k)?[0])) } else { Ok(None) } };
        Ok(match one("epoch_utc_s")? {
            Some(epoch) => Experiment {
                epoch,
                span_s: one("span_s")?.ok_or_else(|| anyhow::anyhow!("sector-states.h5: span_s"))?,
                carrier_hz: one("carrier_hz")?.ok_or_else(|| anyhow::anyhow!("sector-states.h5: carrier_hz"))?,
                sample_rate_hz: one("sample_rate_hz")?.ok_or_else(|| anyhow::anyhow!("sector-states.h5: sample_rate_hz"))?,
                ipp_s: one("ipp_s")?.ok_or_else(|| anyhow::anyhow!("sector-states.h5: ipp_s"))?,
                echo_dir: "echoes".into(),
                echo_shards: one("echo_shards")?.ok_or_else(|| anyhow::anyhow!("sector-states.h5: echo_shards"))? as usize,
            },
            None => Experiment {
                epoch: chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64 * 1e-6,
                span_s: 14400.,
                carrier_hz: 440e6,
                sample_rate_hz: 4e6,
                ipp_s: 0.062,
                echo_dir: "experiment-1652-2100/echoes".into(),
                echo_shards: 128,
            },
        })
    }
    /// Geometry blocks of 600 s.
    pub fn blocks(&self) -> usize {
        (self.span_s / 600.).round() as usize
    }
}
pub fn interp(t: &[f64], x: &[f64], v: f64) -> f64 {
    let i = t
        .partition_point(|a| *a <= v)
        .saturating_sub(1)
        .min(t.len() - 2);
    let a = (v - t[i]) / (t[i + 1] - t[i]);
    x[i] * (1. - a) + x[i + 1] * a
}
pub fn correlate(x: &[C], r: &[C]) -> Vec<C> {
    let n = (x.len() + r.len() - 1).next_power_of_two();
    let mut a = vec![C::default(); n];
    let mut b = a.clone();
    a[..x.len()].copy_from_slice(x);
    for (i, v) in r.iter().rev().enumerate() {
        b[i] = v.conj();
    }
    let mut plan = rustfft::FftPlanner::new();
    let fft = plan.plan_fft_forward(n);
    fft.process(&mut a);
    fft.process(&mut b);
    for (i, v) in a.iter_mut().enumerate() {
        *v *= b[i]
    }
    plan.plan_fft_inverse(n).process(&mut a);
    a[r.len() - 1..r.len() - 1 + x.len()]
        .iter()
        .map(|v| v / (n * r.len()) as f64)
        .collect()
}
// Analytic waveform ported from jvierine/lfm_meteor matched_filter.py::lfm,
// inspected at 7329760. Explicit zero-delay correlation replaces its centred
// convolution indexing; normalization is unit amplitude instead of pulse energy.
pub fn reference(h: &Header) -> Result<Vec<C>> {
    let duration = h.pulse_us * 1e-6;
    let n = (duration * h.fs).round() as usize;
    let bw = h.bandwidth()?;
    ensure!(h.wave == 0 && bw <= h.fs, "unsupported LFM layout");
    Ok((0..n)
        .map(|i| {
            let t = i as f64 / h.fs;
            C::from_polar(
                1.,
                2. * std::f64::consts::PI * (t * bw / 2. - bw / (2. * duration) * t * t),
            )
        })
        .collect())
}
pub fn stamp(t: f64) -> String {
    Utc.timestamp_opt(t as i64, 0)
        .unwrap()
        .format("%Y-%m-%d %H:%M:%S UTC")
        .to_string()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn matched_delay_doppler_power() {
        let h = Header {
            utc: 0.,
            ns: 16000,
            fs: 4e6,
            wave: 0,
            bw: 1,
            freq: 440e6,
            front_us: 0.,
            ipp_us: 62000.,
            pulse_us: 2000.,
            az: 0.,
            el: 0.,
            code_us: 1999.,
        };
        let r = reference(&h).unwrap();
        let mut x = vec![C::default(); h.ns];
        let delay = 1730;
        for (i, v) in r.iter().enumerate() {
            let fd = 650.;
            let t = (delay + i) as f64 / h.fs;
            x[delay + i] = v
                * C::from_polar(1., 2. * std::f64::consts::PI * fd * t)
                * C::from_polar(1., -2. * std::f64::consts::PI * fd * t);
        }
        let y = correlate(&x, &r);
        let peak = (0..y.len())
            .max_by(|a, b| y[*a].norm_sqr().total_cmp(&y[*b].norm_sqr()))
            .unwrap();
        assert_eq!(peak, delay);
        assert!((y[delay].norm_sqr() - 1.).abs() < 1e-10);
    }
    #[test]
    fn bad_header_rejected() {
        assert!(Header::parse(&[0; 1024]).is_err());
    }
}

#[cfg(test)]
mod io_tests {
    use super::*;
    use std::io::Write;
    #[test]
    fn signed_qi_and_utc_header() {
        let p = std::env::temp_dir().join(format!("lunar-raw-{}.bin", std::process::id()));
        let mut b = [0u8; 1024];
        b[..4].copy_from_slice(&0xaaaa5555u32.to_le_bytes());
        b[1020..].copy_from_slice(&0xaa5555aau32.to_le_bytes());
        b[12] = 11;
        b[13] = 26;
        b[15] = 28;
        b[14] = 0;
        b[17] = 51;
        b[16] = 58;
        b[764] = 1;
        b[768..772].copy_from_slice(&2u32.to_le_bytes());
        b[980..982].copy_from_slice(&62000u16.to_le_bytes());
        b[988..990].copy_from_slice(&2000u16.to_le_bytes());
        {
            let mut f = File::create(&p).unwrap();
            f.write_all(&b).unwrap();
            for v in [i32::MIN, -7, 9, i32::MAX] {
                f.write_all(&v.to_le_bytes()).unwrap();
            }
        }
        let mut f = File::open(&p).unwrap();
        let (h, x) = next_frame(&mut f).unwrap().unwrap();
        assert_eq!(stamp(h.utc), "2026-11-27 16:51:58 UTC");
        assert_eq!(x[0], C::new(-7., i32::MIN as f64));
        assert_eq!(x[1], C::new(i32::MAX as f64, 9.));
        assert!(next_frame(&mut f).unwrap().is_none());
        std::fs::remove_file(p).unwrap();
    }
    #[test]
    fn hdf_signed_values_roundtrip() {
        let p = std::env::temp_dir().join(format!("lunar-hdf-{}.h5", std::process::id()));
        {
            let f = hdf5::File::create(&p).unwrap();
            save_vec(&f, "signed", &[-3., 0., 5.]).unwrap();
        }
        {
            let f = hdf5::File::open(&p).unwrap();
            assert_eq!(read_vec(&f, "signed").unwrap(), vec![-3., 0., 5.]);
        }
        std::fs::remove_file(p).unwrap();
    }
}

pub mod healpix;
pub mod resample;

pub mod spice;

pub mod cheby;

pub mod deconvolution;

pub mod mapping;
pub mod scattering;
pub mod surface;

/// Requested scientific intensity convention: black is low, white is high.
#[cfg(feature = "plot")]
pub fn power_colormap() -> rustplotlib::ColorMap {
    rustplotlib::ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]])
        .expect("fixed valid black-to-white color endpoints")
}
pub mod reference_frame;
pub mod response;
pub mod terrain;

pub mod native_lfm;
#[cfg(feature = "mpi")]
pub mod patch_focus;
#[cfg(feature = "mpi")]
pub mod empirical_native;
#[cfg(feature = "mpi")]
pub mod patch_decode;

pub mod bistatic_radiometry;
pub mod pds70;
