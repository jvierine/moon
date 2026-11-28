use anyhow::Result;
use lunar_sar::{frame::Frame, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let depth: u8 = a[2].parse()?;
    let frames = hdf5::File::open(p.join("healpix/frames.h5"))?;
    let fm = Frame {
        data: read_vec(&frames, "mid_frame")?.try_into().unwrap(),
    };
    let mut ids = vec![];
    let mut lat = vec![];
    let mut lon = vec![];
    for id in 0..12u64 << (2 * depth) {
        let (l, b) = cdshealpix::nested::center(depth, id);
        let v = [
            1737.4 * b.cos() * l.cos(),
            1737.4 * b.cos() * l.sin(),
            1737.4 * b.sin(),
        ];
        if fm.incidence_cos(v) > 0. {
            ids.push(id);
            lat.push(b.to_degrees());
            lon.push(l.to_degrees());
        }
    }
    let dir = p.join(format!("focused-globe-o{depth}"));
    std::fs::create_dir_all(&dir)?;
    let out = hdf5::File::create(dir.join("seed.h5"))?;
    save_vec(&out, "latitude_deg", &lat)?;
    save_vec(&out, "longitude_east_deg", &lon)?;
    save_vec(&out, "healpix_order", &[depth as f64])?;
    for n in ["utc_extent_s", "mid_view_unit"] {
        save_vec(&out, n, &read_vec(&frames, n)?)?;
    }
    out.new_dataset::<u64>()
        .shape(ids.len())
        .create("nested_index")?
        .write_raw(&ids)?;
    println!("{} visible HEALPix cell centres, order {depth}", ids.len());
    Ok(())
}
