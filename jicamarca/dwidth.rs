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
    let maps = [load("jro-pol-v19"), load("jro-pol-v20")];
    for (row, (name, l, b)) in [
("Diagonal",6.9f64,22.3f64),
("Limb",-90.,-66.),
    ]
    .into_iter()
    .enumerate()
    {
        let (s, c) = b.to_radians().sin_cos();
        for k in 0..2 {
            let a: Vec<f64> = (0..25921)
                .map(|i| {
                    let u = ((i % 161) as f64 - 80.) * 2.5 / 1737.4;
                    let v = ((i / 161) as f64 - 80.) * 2.5 / 1737.4;
                    let z = (1. - u * u - v * v).sqrt();
                    let j = ((90. - (v * c + z * s).asin().to_degrees()) * 32.) as usize;
                    let i = ((180. + l + u.atan2(z * c - v * s).to_degrees()) * 32.) as usize;
                    (maps[k][j * 11520 + i] as f64 - 1.) * 48. / 254. - 24.
                })
                .collect();
if row==0{
for (xc,yc,slope) in [(140.,-75.,0.72),(-115.,55.,0.4)]{
let mut p=[0.;33];let mut n=[0.;33];
for (i,v) in a.iter().enumerate(){let x=(i%161)as f64*2.5-200.-xc;let y=(i/161)as f64*2.5-200.-yc+x*slope;
if x.abs()<=40.&&y.abs()<9.{let j=(x/2.5+16.).round() as usize;p[j]+=10f64.powf(*v/10.);n[j]+=1.;}}
for i in 0..33{p[i]/=n[i];}
let j=(0..33).max_by(|&i,&j|p[i].total_cmp(&p[j])).unwrap();println!("{k} {xc} width {:.1} peak at {:.1}",2.5*p.iter().sum::<f64>()/p[j],j as f64*2.5-40.);
}}}}}
