fn main() -> Result<(), Box<dyn std::error::Error>> {
    let f = hdf5::File::open("independent.h5")?;
    let h = hdf5::File::create("squint-model.h5")?;
    for name in ["west", "east"] {
        let a = f.dataset(name)?.read_raw::<f64>()?;
        for (label, st, sr) in [
            ("constant", 100., 0.1),
            ("slow", 1.5, 0.35),
            ("dynamic", 0.6, 0.4),
            ("broad", 1.5, 1.2),
        ] {
            let mut err = [0.; 4];
            let mut n = 0.;
            let mut values = vec![];
            for i in 0..10 {
                for j in 0..17 {
                    let mut d = [0.; 3];
                    for k in 0..2 {
                        let mut norm = 0.;
                        for u in 0..10 {
                            for t in 1..15 {
                                let w = (-0.5
                                    * (((u as f64 - i as f64) / sr).powi(2)
                                        + ((t as f64 - j as f64) / st).powi(2)))
                                .exp();
                                d[k] += a[4 * (17 * u + t) + k] * w;
                                norm += w;
                            }
                        }
                        d[k] /= norm;
                    }
                    values.push(0.5 * (d[0] + d[1]));
                    if (2..14).contains(&j) {
                        for k in 0..2 {
                            let v = a[4 * (17 * i + j) + k];
                            err[0] += v * v;
                            err[1] += (v - d[1 - k]).powi(2);
                            err[2] += (v - 0.7 * d[1 - k]).powi(2);
                            err[3] += (v - 0.5 * d[1 - k]).powi(2);
                            n += 1.;
                        }
                    }
                }
            }
            println!(
                "{name} {label} {:.3?}",
                err.map(|q| (q / n).sqrt().to_degrees())
            );
            h.new_dataset::<f64>()
                .shape([10, 17])
                .create(format!("{name}_{label}").as_str())?
                .write_raw(&values)?;
        }
    }
    Ok(())
}
