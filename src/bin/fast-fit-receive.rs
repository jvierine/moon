//! Estimate a smooth FAST gain in the main lobe using absolute 430 MHz reference tiles.
//! Validation holds out each reference quadrangle in turn.
use anyhow::{ensure, Result};
use lunar_sar::{
    read_vec, save_vec,
    spice::{add, mul, norm, sub, V},
    text,
};
use std::path::Path;

#[allow(dead_code)]
#[path = "patch_support/frame.rs"]
mod frame;

#[path = "fast_support/radiometry.rs"]
mod radiometry;
const DWELLS: [&str; 12] = [
    "p1-A", "p1-B", "p1-C", "p1-D", "p1-E", "p1-F", "p2-A", "p2-B", "p2-C", "p2-D", "p2-E", "p2-F",
];
const REGIONS: [&str; 9] = [
    "fara", "jura", "cris", "arist", "canon", "humo", "mitch", "nico", "zucc",
];
const N: usize = 16;
fn dot(a: V, b: V) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn unit(a: V) -> V {
    mul(a, norm(a).recip())
}
fn vec_at(lon: f64, lat: f64) -> V {
    let (s, c) = lat.to_radians().sin_cos();
    let (u, v) = lon.to_radians().sin_cos();
    [c * v, c * u, s]
}
fn laea(x: f64, y: f64) -> V {
    let (s, c) = (-5_f64).to_radians().sin_cos();
    let r2 = (x * x + y * y) / 1737.4_f64.powi(2);
    let k = (1. - r2 / 4.).max(0.).sqrt() / 1737.4;
    [
        (1. - r2 / 2.) * c - k * y * s,
        k * x,
        (1. - r2 / 2.) * s + k * y * c,
    ]
}
struct Dwell {
    bore: V,
    east: V,
    north: V,
}
impl Dwell {
    fn offsets(&self, pos: V) -> (f64, f64) {
        let d = sub(pos, self.bore);
        (
            dot(d, self.east) * 1737.4 / 350.,
            dot(d, self.north) * 1737.4 / 350.,
        )
    }
}
struct Row {
    dwell: usize,
    region: usize,
    x: f64,
    y: f64,
    rhs: f64,
}
impl Row {
    fn coefficients(&self) -> [f64; N] {
        let mut v = [0.; N];
        v[self.dwell] = 1.;
        v[12] = self.x * self.x;
        v[13] = self.y * self.y;
        v[14] = 2. * self.x * self.y;
        v[15] = (self.x * self.x + self.y * self.y).powi(2);
        v
    }
    fn predict(&self, model: &[f64; N]) -> f64 {
        model
            .iter()
            .zip(self.coefficients())
            .map(|(a, b)| a * b)
            .sum()
    }
}
fn fit(rows: &[Row], exclude: Option<usize>) -> ([f64; N], [usize; 12]) {
    let mut counts = [0; 12];
    let input: Vec<_> = rows
        .iter()
        .filter(|r| Some(r.region) != exclude)
        .map(|r| {
            counts[r.dwell] += 1;
            (r.coefficients(), r.rhs)
        })
        .collect();
    let mut model = [0.; N];
    for it in 0..12 {
        let mut normal = [[0.; N + 1]; N];
        for (i, r) in normal.iter_mut().enumerate() {
            r[i] = if i < 12 { 1e-6 } else { 1. };
        }
        for (x, y) in &input {
            let prediction: f64 = x.iter().zip(model).map(|(a, b)| a * b).sum();
            let resid = (prediction - y).abs();
            let w = if it == 0 {
                1.
            } else {
                (1.5 / resid.max(1.5)).sqrt()
            };
            for i in 0..N {
                normal[i][N] += w * x[i] * y;
                for j in 0..N {
                    normal[i][j] += w * x[i] * x[j];
                }
            }
        }
        for i in 0..N {
            let d = normal[i][i];
            for j in i..=N {
                normal[i][j] /= d;
            }
            for k in i + 1..N {
                let v = normal[k][i];
                for j in i..=N {
                    normal[k][j] -= v * normal[i][j];
                }
            }
        }
        for i in (0..N).rev() {
            model[i] = normal[i][N] - (i + 1..N).map(|j| normal[i][j] * model[j]).sum::<f64>();
        }
    }
    (model, counts)
}

fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    ensure!(
        (5..=8).contains(&a.len()),
        "usage: fast-fit-receive REFERENCE_TILES CENTRE_DIR STATES_H5 OUT_H5 [REFERENCE_OFFSETS_H5 [MAX_OFFSET_KM [TRANSMIT_FIELD_H5]]]"
    );
    let max_offset = a.get(6).map_or(Ok(350.), |x| x.parse::<f64>())?;
    ensure!(max_offset.is_finite() && max_offset > 0.);
    let field = a
        .get(7)
        .map(|p| -> Result<_> {
            radiometry::Field::load(&hdf5::File::open(p)?)?
                .ok_or_else(|| anyhow::anyhow!("missing transmit correction"))
        })
        .transpose()?;
    let reference_db = if let Some(path) = a.get(5) {
        let h = hdf5::File::open(path)?;
        read_vec(
            &h,
            if h.link_exists("add_db") {
                "add_db"
            } else {
                "reference_adjustments_db"
            },
        )?
    } else {
        vec![0.; REGIONS.len()]
    };
    ensure!(reference_db.len() == REGIONS.len());
    let states = read_vec(&hdf5::File::open(&a[3])?, "mid_frames")?;
    ensure!(!states.is_empty() && states.len() % 36 == 0);
    let mean = unit(
        states
            .chunks_exact(36)
            .map(|d| {
                frame::Frame {
                    data: d.try_into().unwrap(),
                }
                .view()
            })
            .fold([0.; 3], add),
    );
    let east = unit([-mean[1], mean[0], 0.]);
    let north = [
        mean[1] * east[2] - mean[2] * east[1],
        mean[2] * east[0] - mean[0] * east[2],
        mean[0] * east[1] - mean[1] * east[0],
    ];
    let mut pointings = Vec::new();
    for dwell in DWELLS {
        let p = Path::new(&a[2]).join(format!("20221018-{dwell}.h5"));
        let h = hdf5::File::open(p)?;
        let gain = read_vec(&h, "beam_gain_db")?;
        let lon = read_vec(&h, "lon_deg")?;
        let lat = read_vec(&h, "lat_deg")?;
        let sum = gain
            .into_iter()
            .zip(lon.into_iter().zip(lat))
            .filter(|(gain, _)| *gain >= -0.5)
            .map(|(_, (l, b))| vec_at(l, b))
            .fold([0.; 3], add);
        ensure!(norm(sum) > 0.);
        pointings.push(Dwell {
            bore: unit(sum),
            east,
            north,
        });
    }
    let out = hdf5::File::create_excl(&a[4])?;
    if let Some(f) = &field {
        f.save(&out)?;
    }
    save_vec(&out, "max_offset_km", &[max_offset])?;
    save_vec(&out, "reference_adjustments_db", &reference_db)?;
    text(&out, "reference_regions", &REGIONS.join(" "))?;
    for pol in ["oc", "sc"] {
        let mut rows = Vec::new();
        for (dwell, p) in pointings.iter().enumerate() {
            for (region, label) in REGIONS.iter().enumerate() {
                let path = Path::new(&a[1]).join(format!("{}-{label}-{pol}.h5", DWELLS[dwell]));
                if !path.exists() {
                    continue;
                }
                let h = hdf5::File::open(path)?;
                for t in h
                    .dataset("tile_comparison")?
                    .read_raw::<f64>()?
                    .chunks_exact(6)
                {
                    let (x, y) = p.offsets(laea(t[0], t[1]));
                    if 350. * x.hypot(y) <= max_offset && t[2] > 0. && t[3] > 0. {
                        rows.push(Row {
                            dwell,
                            region,
                            x,
                            y,
                            rhs: reference_db[region] + 10. * (t[3] / t[2]).log10()
                                - field.as_ref().map_or(0., |f| f.at(dwell, t[0], t[1])),
                        });
                    }
                }
            }
        }
        ensure!(rows.len() > N);
        let (model, n) = fit(&rows, None);
        println!(
            "{pol}: {} rows; per-dwell support {n:?}, gain terms {:?}",
            rows.len(),
            &model[12..]
        );
        let mut held_out = Vec::new();
        for (q, region) in REGIONS.iter().enumerate() {
            let (m, training) = fit(&rows, Some(q));
            for r in rows
                .iter()
                .filter(|r| r.region == q && training[r.dwell] >= 10)
            {
                held_out.extend([
                    q as f64,
                    r.dwell as f64,
                    350. * r.x.hypot(r.y),
                    r.predict(&m) - r.rhs,
                ]);
            }
            let mut e: Vec<_> = rows
                .iter()
                .filter(|r| r.region == q && training[r.dwell] >= 10)
                .map(|r| r.predict(&m) - r.rhs)
                .collect();
            e.sort_by(f64::total_cmp);
            if !e.is_empty() {
                let k = e.len();
                println!("{pol} held-out {region}: {k} tiles, median {:+.2} dB, P10/P90 {:+.2}/{:+.2} dB",e[k/2],e[k/10],e[k*9/10]);
            } else {
                println!("{pol} held-out {region}: no dwells with independent calibration support");
            }
        }
        out.new_dataset::<f64>()
            .shape((held_out.len() / 4, 4))
            .create(format!("{pol}_held_out").as_str())?
            .write_raw(&held_out)?;
        save_vec(&out, &format!("{pol}_fit_db"), &model)?;
        save_vec(&out, &format!("{pol}_dwell_samples"), &n.map(|v| v as f64))?;
    }
    save_vec(
        &out,
        "boresight_moon_me",
        &pointings.iter().flat_map(|p| p.bore).collect::<Vec<_>>(),
    )?;
    save_vec(&out, "plane_east_north_moon_me", &[east, north].concat())?;
    text(&out, "dwell_order", &DWELLS.join(" "))?;
    text(&out,"model","Observed-incidence reference / FAST power in dB. The optional transmit and range field is removed before fitting. Each dwell has a residual scale factor; shared smooth terms x^2, y^2, 2xy, (x^2+y^2)^2 across the main lobe. x,y are projected offsets in units of 350 km.")?;
    Ok(())
}
