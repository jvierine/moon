use rustplotlib::*;
fn main()->Result<(),Box<dyn std::error::Error>>{
let h=hdf5::File::open("report.h5")?;
let read=|s:&str|h.dataset(s).unwrap().read_raw::<f64>().unwrap();
let t=read("minutes");
let mut f=Figure::new(IntendedUse::Custom{width_mm:200.,font_pt:11.});
f.width_mm=200.;f.height_mm=148.;f.raster_dpi=175.;
for j in 0..2{
let mut ax=Axes::new([0.,17.],if j==0{[-1.6,0.1]}else{[-12.,9.]},if j==0{""}else{"Minutes after 00:00 UTC"},if j==0{"Relative TEC (TECU)"}else{"Offset (mTECU)"});
ax.xticks=(0..9).map(|i|i as f64*2.).collect();
let mut p=Panel::new(Rect::new(24.,if j==0{16.}else{83.},168.,48.),ax);
if j==0{p.labels.push(Label::new("Jicamarca · 22 October 2015 · Phase-equivalent slant TEC",108.,8.));}
for name in if j==0{vec!["tec"]}else{vec!["Harpalus","Plato","Moretus"]}{
p.plot(t.iter().zip(read(name)).map(|(x,y)|[*x,y]).collect::<Vec<_>>(),name);
}
if j==0{p.legend=None;}else{p.legend.as_mut().unwrap().position=LegendPosition::OutsideAboveCenter;}
f.panels.push(p);
}
f.save("tec.png")?;f.save("tec.pdf")?;
f=Figure::new(IntendedUse::Custom{width_mm:220.,font_pt:11.});
f.width_mm=220.;f.height_mm=205.;f.raster_dpi=170.;
let id=f.scale(Scale::new([-8.,13.],Normalization::Linear,ColorMap::listed((0..256).map(|i|[i as f64/255.;3]).collect())?)?);
let e:Vec<_>=(0..372).map(|i|i as f64-185.5).collect();
for (j,n) in ["Tycho","Copernicus"].iter().enumerate(){
for k in 0..2{
let mut ax=Axes::new([-185.,185.],[-185.,185.],if j==1{"East (km)"}else{""},if k==0{"North (km)"}else{""});
ax.xticks=vec![-100.,0.,100.];ax.yticks=ax.xticks.clone();ax.show_x_axis=j==1;ax.show_y_axis=k==0;
let x=20.+k as f64*89.;let y=12.+j as f64*92.;
let mut p=Panel::new(Rect::new(x,y,83.,83.),ax);
p.pcolormesh(e.clone(),e.clone(),read(&format!("{}{}",n,k)),id)?;
p.labels.push(Label::new(format!("{} · {}",n,if k==0{"Before"}else{"Spatial autofocus"}),x+41.5,y-4.));f.panels.push(p);
}}
f.colorbars.push(Colorbar::new(Rect::new(197.,12.,3.,175.),id,"Relative Pol power (dB)",vec![-8.,-4.,0.,4.,8.,12.]));
f.save("improvement.png")?;Ok(())}
