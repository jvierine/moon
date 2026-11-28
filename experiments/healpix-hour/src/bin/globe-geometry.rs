use anyhow::Result;
use lunar_sar::{cheby::*, frame::Frame, spice::mul, *};
use std::path::Path;
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let depth: u8 = a.get(2).map(|s| s.parse().unwrap()).unwrap_or(7);
    let h = hdf5::File::open(p.join("healpix/frames.h5"))?;
    let frames: Vec<Frame> = read_vec(&h, "frames")?
        .chunks_exact(36)
        .map(|x| Frame {
            data: x.try_into().unwrap(),
        })
        .collect();
    let fm = Frame {
        data: read_vec(&h, "mid_frame")?.try_into().unwrap(),
    };
    let centre: Vec<_> = frames.iter().map(|f| f.delay([0.; 3])).collect();
    let cc = fit(&centre);
    let mut ids = vec![];
    let mut lat = vec![];
    let mut lon = vec![];
    let mut xyz = vec![];
    let mut pc = vec![];
    let mut inc = vec![];
    for id in 0..(12u64 << (2 * depth)) {
        let (l, b) = cdshealpix::nested::center(depth, id);
        let v = mul([b.cos() * l.cos(), b.cos() * l.sin(), b.sin()], 1737.4);
        let mu = fm.incidence_cos(v);
        if mu <= 0. {
            continue;
        }
        ids.push(id);
        lat.push(b.to_degrees());
        lon.push(l.to_degrees());
        xyz.extend(v);
        inc.push(mu.acos().to_degrees());
        let d: Vec<_> = frames
            .iter()
            .zip(&centre)
            .map(|(f, c)| f.delay(v) - c)
            .collect();
        pc.extend(fit(&d));
    }
    let dir = p.join(format!("focused-globe-o{depth}"));
    std::fs::create_dir_all(&dir)?;
    let o = hdf5::File::create(dir.join("geometry.h5"))?;
    for (name, v) in [
        ("point_delay_coefficients", pc),
        ("centre_delay_coefficients", cc),
        ("latitude_deg", lat),
        ("longitude_east_deg", lon),
        ("surface_xyz_km", xyz),
        ("incidence_deg", inc),
        ("utc_extent_s", read_vec(&h, "utc_extent_s")?),
        ("mid_view_unit", read_vec(&h, "mid_view_unit")?),
    ] {
        save_vec(&o, name, &v)?;
    }
    o.new_dataset::<u64>()
        .shape(ids.len())
        .create("nested_index")?
        .write_raw(&ids)?;
    save_vec(&o, "healpix_order", &[depth as f64])?;
    println!("{} visible surface cells, order {depth}", ids.len());
    Ok(())
}
