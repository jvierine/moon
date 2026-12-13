//! Global sunlight exclusion test on the LOLA 64 pixels/degree meridian profiles.
//! A clear ray at local solar transit rules out permanent shadow for that DEM vertex.
use anyhow::{ensure, Result};
use lunar_sar::text;
use std::{env, fs};
const NX: usize = 23040;
const NY: usize = 11520;
fn main() -> Result<()> {
    let a: Vec<_> = env::args().collect();
    ensure!(a.len() == 3, "lunar-noon-visibility LDEM_64_IMG OUTPUT_H5");
    let bytes = fs::read(&a[1])?;
    ensure!(bytes.len() == NX * NY * 2);
    let mut unknown = vec![0u8; NX * NY];
    // On a meridian use the coordinate perpendicular to the outgoing Sun ray.
    // At local transit rays are exactly in this plane. For declinations between -1.7
    // and +1.7 deg, the equatorward ray is the lowest elevation at |latitude|>1.7.
    // Close to the equator test rays arriving from both sides of the local zenith.
    for north in [true, false] {
        let mut upper = vec![f64::NEG_INFINITY; NX];
        for k in 0..NY {
            let row = if north { NY - 1 - k } else { k };
            let latitude = 90. - (row as f64 + 0.5) / 64.;
            let towards_pole = if north { latitude } else { -latitude };
            let sine = (towards_pole + 1.7).to_radians().sin();
            for x in 0..NX {
                let i = row * NX + x;
                let dn = i16::from_le_bytes([bytes[2 * i], bytes[2 * i + 1]]);
                ensure!(dn != i16::MIN, "LOLA no data at row {row}, column {x}");
                let v = (1737.4 + 0.0005 * f64::from(dn)) * sine;
                if towards_pole >= -1.7 && v <= upper[x] + 1e-9 {
                    unknown[i] = 1;
                }
                upper[x] = upper[x].max(v);
            }
        }
    }
    let h = hdf5::File::create_excl(&a[2])?;
    h.new_dataset::<u8>()
        .shape((NY, NX))
        .chunk((64, 512))
        .deflate(4)
        .create("local_noon_unresolved")?
        .write_raw(&unknown)?;
    for (lo, hi) in [(0., 45.), (45., 58.), (58., 65.), (65., 90.)] {
        let mut total = 0;
        let mut unresolved = 0u64;
        for (j, row) in unknown.chunks_exact(NX).enumerate() {
            let lat = (90. - (j as f64 + 0.5) / 64.).abs();
            if lat >= lo && lat < hi {
                total += NX;
                unresolved += row.iter().map(|x| u64::from(*x)).sum::<u64>();
            }
        }
        println!(
            "|latitude| {lo}..{hi}: {} clear at local noon, {unresolved} unresolved of {total}",
            total as u64 - unresolved
        );
    }
    text(&h,"method","LOLA LDEM_64 meridian surface segments. Continuous present-day subsolar declination bracket +/-1.7 degrees, all longitudes. A clear solar centre at local noon suffices to rule out permanent shadow. Other cells are unresolved by this exclusion test. Sub-grid terrain, pits, and overhangs are unresolved.")?;
    Ok(())
}
