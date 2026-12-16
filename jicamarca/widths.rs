fn blur(p: &[f32], w: usize, sx: f32, sy: f32, wrap: bool) -> Vec<f32> {
    let h = p.len() / w;
    let mut src = p.to_vec();
    for (axis, s) in [sx, sy].iter().enumerate() {
        let r = (3. * s).ceil() as isize;
        let kernel: Vec<_> = (-r..=r)
            .map(|d| (-0.5 * (d as f32 / s).powi(2)).exp())
            .collect();
        let mut dst = vec![0.; src.len()];
        for (i, v) in dst.iter_mut().enumerate() {
            let mut sum = 0.;
            let mut n = 0.;
            for (d, &a) in (-r..=r).zip(&kernel) {
                let j = if axis == 0 {
                    let x = (i % w) as isize + d;
                    if !wrap && !(0..w as isize).contains(&x) {
                        continue;
                    }
                    i - i % w + x.rem_euclid(w as isize) as usize
                } else {
                    let y = (i / w) as isize + d;
                    if !(0..h as isize).contains(&y) {
                        continue;
                    }
                    y as usize * w + i % w
                };
                let q = src[j];
                if q.is_finite() {
                    sum += a * q;
                    n += a
                }
            }
            *v = sum / n;
        }
        src = dst;
    }
    src
}
fn main()->hdf5::Result<()> {
for model in ["pairfit","strong","weak","cascade"]{
let f=hdf5::File::open(format!("{model}.h5"))?;
let data=f.dataset("South/pol")?.read_raw::<f32>()?;
for k in [0,3,5] {
let a=blur(&data[25921*k..][..25921],161,0.95,0.95,false);
print!("{model} {k} ");
for (xc,yc) in [(84.,-43.),(-74.,18.)]{
let mut p=[0f64;31];let mut n=[0.;31];
for (i,v) in a.iter().enumerate(){
let d=(i%161)as f64*1.5-120.-xc;
let y=(i/161)as f64*1.5-120.-yc+d*0.39;
if d.abs()<=22.5 && y.abs()<6.{let j=(d/1.5+15.)as usize;p[j]+=*v as f64;n[j]+=1.;}}
for i in 0..31{p[i]=(p[i]/n[i]).max(0.);}
let j=(0..31).max_by(|&i,&j|p[i].total_cmp(&p[j])).unwrap();
print!("width {:.1} peak {:.2} offset {:.1}  ",1.5*p.iter().sum::<f64>()/p[j],p[j],(j as f64-15.)*1.5);
}println!();
}}
Ok(())}
