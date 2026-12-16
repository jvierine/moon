use hdf5::{File,types::VarLenUnicode};
use std::str::FromStr;
fn main()->Result<(),Box<dyn std::error::Error>>{
let f=File::open_rw("smooth-screen.h5")?;
let h=File::open("tracked.h5")?;
let t=h.dataset("utc")?.read_raw::<f64>()?;
let u:Vec<_>=t[..4080].chunks(80).map(|v|v.iter().sum::<f64>()/80.).collect();
f.new_dataset_builder().with_data(&u).create("utc_unix_s")?;
for(k,v)in [("units","phase corrections in radians, applied as exp(+i phase) after limb correction"),("geometry","W{longitude_deg_east}_{latitude_deg_north} at 6 degree intervals. Bilinear interpolation onto patch grids. 24.96 s blocks."),("solution","gentle. gain datasets are log concentration changes on fit, selection, and check samples. Positive selection gain used in v15. Overlapping patches and speckle mean samples are correlated."),("processing","samples.rs smooth.rs only.rs map15.rs. Phase anchor fold.h5. Pol only. No differential squint adjustment in v15.")]{f.new_attr::<VarLenUnicode>().shape(()).create(k)?.write_scalar(&VarLenUnicode::from_str(v)?)?;}
Ok(())}
