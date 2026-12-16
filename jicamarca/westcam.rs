fn load(path: &str) -> Vec<u8> {
    let idx = std::fs::read_to_string(format!("{path}/index.json")).unwrap();
    let mut a = vec![0; 11520 * 5760];
    let data = std::fs::read(format!("{path}/level-5.pack")).unwrap_or_default();
    for (i, key) in idx
        .split("\"5\":[")
        .nth(1)
        .unwrap()
        .split(']')
        .next()
        .unwrap()
        .split(',')
        .enumerate()
    {
        let key = key.trim().trim_matches('"');
        let (x, y) = key.split_once('_').unwrap();
        let x = x.parse::<usize>().unwrap();
        let y = y.parse::<usize>().unwrap();
        let bytes = if data.is_empty() {
            std::fs::read(format!("{path}/5/{key}.bin")).unwrap()
        } else {
            data[i * 32400..][..32400].to_vec()
        };
        if bytes.len() != 32400 {
            println!("{path} {key} {}", bytes.len());
            continue;
        }
        for j in 0..180 {
            a[(180 * y + j) * 11520 + 180 * x..][..180].copy_from_slice(&bytes[180 * j..][..180]);
        }
    }
    a
}
fn main(){
let m=load("jro-pol-v19");
let mut best=1e9;
for ii in -1350..-860{let l=ii as f64/10.;
for jj in -840..50{let b=jj as f64/10.;let(s,c)=b.to_radians().sin_cos();
for r in (1008..1027).step_by(3){
let get=|x:f64,y:f64|{let u=(x-1510.)/r as f64;let v=(806.-y)/r as f64;
let z=(1.-u*u-v*v).max(0.).sqrt();let lat=(v*c+z*s).asin();let lon=l.to_radians()+u.atan2(c*z-s*v);let dl=lon+0.108663;let (sb,cb)=(-0.087191f64).sin_cos();
let a=lat.cos()*dl.sin();let d=lat.sin()*cb-lat.cos()*dl.cos()*sb;
(lat.sin()*sb+lat.cos()*dl.cos()*cb,0.98967*d-0.143365*a,lon.to_degrees(),lat.to_degrees())};
let mut score=0.;
for(x,y) in [(2005.,103.),(1800.,550.),(1580.,930.),(1340.,1290.)]{score+=(get(x,y).0-0.0047).powi(2);}
for(x,y) in [(2005.,103.),(2240.,310.),(2410.,550.),(2495.,790.)]{score+=(get(x,y).1+0.09).powi(2);}
if score<best{best=score;println!("{score} {l} {b} {r} {:?}",get(1730.,865.));}
}}}}
