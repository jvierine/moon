//! Compare independent focus centres imaging the same aperture and the same terrain.
use super::surface::N;
use anyhow::Result;
use std::collections::BTreeMap;
#[derive(Default)]
pub struct Comparison {
    blocks: BTreeMap<(usize, usize, usize), [f64; 5]>,
}
impl Comparison {
    pub fn add(
        &mut self,
        d: usize,
        k: usize,
        original: [f64; 2],
        extra: Option<([f64; 2], f64)>,
        scale: [f64; 2],
        edge: f64,
    ) {
        let Some((raw, weight)) = extra else { return };
        if edge < 0.05 || weight < 0.05 {
            return;
        }
        let b = self.blocks.entry((d, k % N / 32, k / N / 32)).or_default();
        b[0] += 1.;
        for ch in 0..2 {
            b[ch + 1] += original[ch];
            b[ch + 3] += raw[ch] * scale[ch];
        }
    }
    pub fn save(&self, h: &hdf5::File) -> Result<()> {
        let mut rows = vec![];
        for (&(d, x, y), b) in &self.blocks {
            if b[0] < 64. {
                continue;
            }
            rows.extend([
                d as f64,
                x as f64 * 32. + 16. - 2600.,
                y as f64 * 32. + 16. - 2600.,
            ]);
            rows.extend(b)
        }
        if rows.is_empty() {
            return Ok(());
        }
        h.new_dataset::<f64>()
            .shape((rows.len() / 8, 8))
            .create("same_aperture_dwell_x_y_n_original_oc_sc_extra_oc_sc")?
            .write_raw(&rows)?;
        lunar_sar::text(h,"common_aperture_check","Equal ground samples and identical dwell. Both supports exceed 0.05. At least 64 common 1 km pixels per 32 km block. Columns 4 to 7 are linear signed power sums on exactly those samples, before the common dwell transfer.")?;
        for ch in 0..2 {
            let mut v: Vec<_> = rows
                .chunks_exact(8)
                .filter(|r| r[ch + 4] > 0. && r[ch + 6] > 0.)
                .map(|r| 10. * (r[ch + 6] / r[ch + 4]).log10())
                .collect();
            v.sort_by(f64::total_cmp);
            if !v.is_empty() {
                let n = v.len();
                eprintln!("Same aperture {} n={n} supplemental / original P10 median P90 {:.2} {:.2} {:.2} dB",["OC","SC"][ch],v[n/10],v[n/2],v[9*n/10]);
            }
        }
        Ok(())
    }
}
