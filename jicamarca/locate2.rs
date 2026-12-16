const SITES: [(&str, f64, f64); 12] = [
    ("Archimedes", -3.9931, 29.7172),
    ("Anaxagoras", -10.1712, 73.481),
    ("Carpenter", -51.2336, 69.5156),
    ("Copernicus", -20.0786, 9.6209),
    ("Moretus", -5.947, -70.6346),
    ("Philolaus", -32.8845, 72.2221),
    ("Plato", -9.3825, 51.6192),
    ("Pythagoras", -62.9759, 63.6814),
    ("Schomberger", 24.6912, -76.6392),
    ("Tycho", -11.2153, -43.2958),
    ("Zucchius", -50.6484, -61.3822),
    ("Harpalus", -43.4938, 52.7316),
];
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
let m=load("jro-pol-v16");let im=std::fs::read("/tmp/shot.raw").unwrap();
let mut candidates=vec![];
for j in 200..5500{
let lat=90.-j as f64/32.;let b=lat.to_radians();
let l=-6.226-( (0.00473+0.08708*b.sin())/(0.9962*b.cos())).acos().to_degrees();
if !l.is_finite(){continue}
let col=(180.+l)*32.;
let sl= -0.087/b.cos();
for k in 0..55{
let r=0.28*1.039f64.powi(k);
let mut a=[0.;6];
for y in (160..442).step_by(8){for x in (100..390).step_by(8){
let u=(x-53)as f64*r;let v=(y-300)as f64*r;
let i=(col+(u+v*(sl+0.05))/b.cos()).round()as usize;
let h=(j as f64+v-u*(sl+0.05)).round()as usize;
if h>=5760||i>=11520{continue}
let p=im[(540*y+x)as usize] as f64;let q=m[h*11520+i]as f64;
let q=if q==0.{80.}else{q};
for (t,c) in a.iter_mut().zip([1.,p,q,p*p,q*q,p*q]){*t+=c}
}}
let [n,p,q,pp,qq,pq]=a;if n<540.{continue}
let corr=(n*pq-p*q)/((n*pp-p*p)*(n*qq-q*q)).sqrt();
candidates.push((corr,lat,l,r));}}
candidates.sort_by(|a,b|b.0.total_cmp(&a.0));let mut best=vec![];for a in candidates{if best.iter().all(|&b:&f64| (b-a.1).abs()>1.){println!("{a:.3?}");best.push(a.1);if best.len()==10{break}}}}
