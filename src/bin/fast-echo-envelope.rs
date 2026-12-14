//! Compare measured lunar power in four disjoint gate sets with the off-echo power.
use anyhow::{ensure, Result};
use lunar_sar::{read_vec, save_vec, text};
use ndarray::s;

const FIRST_GATE: usize = 220;
const STRIDE: usize = 32;
const GATES: usize = 118;
const GROUPS: usize = 4;

fn gate_means(iq: &[f32]) -> [f64; GROUPS] {
    let mut power = [0.; GROUPS];
    let mut counts = [0; GROUPS];
    for (i, z) in iq.chunks_exact(2).enumerate() {
        let group = i % GROUPS;
        power[group] += f64::from(z[0]).powi(2) + f64::from(z[1]).powi(2);
        counts[group] += 1;
    }
    std::array::from_fn(|group| power[group] / f64::from(counts[group]))
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(args.len() == 3, "fast-echo-envelope ECHO_SHARD NEW_H5");
    let input = hdf5::File::open(&args[1])?;
    let utc = read_vec(&input, "utc_s")?;
    let valid = input.dataset("valid")?.read_raw::<i8>()?;
    ensure!(!utc.is_empty() && valid.len() == utc.len());
    let mut channels = Vec::new();
    for pol in ["oc", "sc"] {
        let voltage = input.dataset(&format!("{pol}_echo"))?;
        let shape = voltage.shape();
        let end = FIRST_GATE + (GATES - 1) * STRIDE + 1;
        ensure!(shape.len() == 3 && shape[0] == utc.len() && shape[1] >= end && shape[2] == 2);
        let noise = read_vec(&input, &format!("{pol}_noise_power"))?;
        ensure!(noise.len() == utc.len());
        let mut means = Vec::with_capacity(GROUPS * utc.len());
        for start in (0..utc.len()).step_by(32) {
            let until = (start + 32).min(utc.len());
            let samples = voltage
                .read_slice::<f32, _, ndarray::Ix3>(s![start..until, FIRST_GATE..end;STRIDE, ..])?;
            ensure!(samples.shape() == [until - start, GATES, 2]);
            for (i, row) in samples.outer_iter().enumerate() {
                if valid[start + i] != 0 {
                    means.extend(gate_means(row.as_slice().unwrap()));
                } else {
                    means.extend([f64::NAN; GROUPS]);
                }
            }
        }
        channels.push((pol, means, noise));
    }
    let out = hdf5::File::create_excl(&args[2])?;
    save_vec(&out, "utc_s", &utc)?;
    out.new_dataset_builder()
        .with_data(&valid)
        .create("valid")?;
    for (pol, means, noise) in channels {
        out.new_dataset::<f64>()
            .shape((utc.len(), GROUPS))
            .create(format!("{pol}_lunar_gate_power").as_str())?
            .write_raw(&means)?;
        save_vec(&out, &format!("{pol}_noise_power"), &noise)?;
    }
    text(&out,"measurement","Per pulse, means of squared native complex voltages in four interleaved groups. Gates 220 through 3964 in steps of 32. Off-echo power is recorded separately in the same squared-voltage units.")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    #[test]
    fn phases_cancel_only_after_voltage_averaging() {
        let mut iq = Vec::new();
        for i in 0..118 {
            let a = (1 + i % 4) as f32;
            iq.extend(if i / 4 % 2 == 0 { [a, 0.] } else { [-a, 0.] });
        }
        assert_eq!(super::gate_means(&iq), [1., 4., 9., 16.]);
    }
}
