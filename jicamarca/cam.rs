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
let mut best=0;
for ii in -240..-110{let l=ii as f64/20.;
for jj in 480..590{let b=jj as f64/20.;let(s,c)=b.to_radians().sin_cos();
for r in 1000..1035{
let get=|x:f64,y:f64|{let u=(x-1510.)/r as f64;let v=(806.-y)/r as f64;
let z=(1.-u*u-v*v).sqrt();let lat=(v*c+z*s).asin().to_degrees();let lon=l+u.atan2(c*z-s*v).to_degrees();
(m[((90.-lat)*32.)as usize*11520+((lon+180.)*32.)as usize]as i32,lon,lat)};
let mut score=0;
for(x,y) in [(1317.,818.),(1379.,850.),(1449.,810.),(1510.,808.),(1554.,789.),(1700.,849.),(1720.,854.),(1854.,908.),(1871.,920.),(1316.,917.),(1299.,919.)]{score+=get(x,y).0.min(199);}
if score>best{best=score;println!("{score} {l} {b} {r} {:?} {:?}",get(1700.,849.),get(1854.,908.));}
}}}}
