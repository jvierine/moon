//! Little-endian Moon-fixed unit vectors in NESTED index order.
use std::io::{BufWriter, Write};
fn main() -> anyhow::Result<()> {
    let order = std::env::args()
        .nth(1)
        .ok_or_else(|| anyhow::anyhow!("missing order"))?
        .parse::<u8>()?;
    anyhow::ensure!(order <= 11);
    let layer = cdshealpix::nested::get(order);
    let mut out = BufWriter::new(std::io::stdout().lock());
    for id in 0..layer.n_hash() {
        let (lon, lat) = layer.center(id);
        for value in [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()] {
            out.write_all(&value.to_le_bytes())?;
        }
    }
    out.flush()?;
    Ok(())
}
