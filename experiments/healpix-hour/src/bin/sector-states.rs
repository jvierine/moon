use anyhow::Result;
use lunar_sar::{*,cheby::nodes,frame::Frame,spice::*};
use std::path::Path;
fn main()->Result<()>{
let a:Vec<_>=std::env::args().collect();let p=Path::new(&a[1]);
let s=Spice::new("/opt/anaconda3/lib/python3.13/site-packages/spiceypy/utils/libcspice.dylib",&p.join("kernels"),"de442s.bsp")?;
let first=chrono::DateTime::parse_from_rfc3339("2026-11-27T16:51:58.952250Z")?.timestamp_micros() as f64*1e-6;
let mut frames=vec![];let mut mid=vec![];let mut velocity=vec![];
for i in 0..24 {
let t=first+i as f64*600.+300.;let et=s.et(t)?;
mid.extend(Frame::prepare(&s,et)?.data);
let unit=|v:V|mul(v,1./norm(v));
velocity.extend(mul(sub(unit(Frame::prepare(&s,et+1.)?.view()),unit(Frame::prepare(&s,et-1.)?.view())),0.5));
for x in nodes(13){frames.extend(Frame::prepare(&s,s.et(t+x*300.)?)?.data);}
}
let h=hdf5::File::create(p.join("sector-states.h5"))?;
save_vec(&h,"frames",&frames)?;save_vec(&h,"mid_frames",&mid)?;save_vec(&h,"view_velocity",&velocity)?;
Ok(())}
