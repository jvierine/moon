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
    let maps = [load("jro-pol-v16"), load("jro-pol-v18")];
    for (row, (name, l, b)) in [
        ("South", -21.492911f64, -38.676386f64),
        ("North", -29.070654, 23.819291),
    ]
    .into_iter()
    .enumerate()
    {
        let (s, c) = b.to_radians().sin_cos();
        for k in 0..2 {
            let a: Vec<f64> = (0..25921)
                .map(|i| {
                    let u = ((i % 161) as f64 - 80.) * 1.5 / 1737.4;
                    let v = ((i / 161) as f64 - 80.) * 1.5 / 1737.4;
                    let z = (1. - u * u - v * v).sqrt();
                    let j = ((90. - (v * c + z * s).asin().to_degrees()) * 32.) as usize;
                    let i = ((180. + l + u.atan2(z * c - v * s).to_degrees()) * 32.) as usize;
                    (maps[k][j * 11520 + i] as f64 - 1.) * 48. / 254. - 24.
                })
                .collect();
if row>0{continue;}let a:Vec<_>=a.iter().map(|v|10f64.powf(v/10.)).collect();print!("{k} ");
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
}
