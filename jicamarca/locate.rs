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
let m=load("jro-pol-v19");let mut best=vec![];
for i in 11520*160..m.len()-11520*160{
if m[i]<179||[-1,1,11520,-11520].iter().any(|&j|m[(i as isize+j)as usize]>m[i]){continue}
let lat=90.-(i/11520)as f64/32.;let lon=(i%11520)as f64/32.-180.;
let (s,c)=lat.to_radians().sin_cos();
for step in 15..66{
let a=step as f64*0.02/1737.4;
for r in -7..8{
let (p,q)=(r as f64*0.04).sin_cos();
let get=|x:f64,y:f64|{
let u=((x-326.)*q+(y-220.)*p)*a;let v=((220.-y)*q+(x-326.)*p)*a;
let z=(1.-u*u-v*v).sqrt();let j=((90.-(v*c+z*s).asin().to_degrees())*32.)as usize;let k=((lon+180.+u.atan2(c*z-s*v).to_degrees())*32.)as usize;
m.get(j*11520+k).copied().unwrap_or(0) as i32};
if get(170.,129.)<148||get(346.,233.)<150{continue}
let mut score=0;
for (x,y) in [(19.,41.),(54.,41.),(162.,125.),(181.,134.),(198.,142.),(216.,150.),(162.,166.),(325.,219.),(345.,232.),(416.,283.),(290.,320.),(80.,246.),(98.,243.),(312.,209.),(333.,226.)]{
score+=get(x,y).min(195)-(get(x,y+16.)+get(x,y-16.))/2;
}
if score>600{best.push((score,lon,lat,step,r));}
}}}
best.sort_by_key(|q|-q.0);for x in best.iter().take(10){println!("{x:?}");}}
