const M:usize=70;
type Block=[C;M];
fn fit(a:&[Block],weight:&[f32])->(Block,Vec<f64>){
 let mut w:Block=std::array::from_fn(|j| C::new(weight[j],0.));
 let mut score=vec![];
 for it in 0..=12{
 let mut g=[C::default();M];let mut s=[[0f64;2];2];
 for(i,row)in a.iter().enumerate(){
 let hold=(i%SIZE/16+i/SIZE/16)%2;
 let u:C=row.iter().zip(w.iter()).map(|(a,b)|a*b).sum();
 let p=u.norm_sqr();s[hold][0]+=p as f64;s[hold][1]+=(p as f64).powi(2);
 if hold==0 && it<12{for j in 0..M{g[j]+=u*row[j].conj()*p}}
 }
 if it==0||it==12{for q in s{score.push(q[1]/q[0].powi(2));}}
 if it==12{break}
 let scale=g.iter().map(|z|z.norm()).sum::<f32>()/40.;
 let angle:Vec<_>=(0..M).map(|j|(g[j]+C::new(0.18*scale,0.)).arg()).collect();
 let mut slope=0.;let mut norm=0.;
 for j in 0..M{let x=j as f32-24.;slope+=weight[j]*angle[j]*x;norm+=weight[j]*x*x;}
 for j in 0..M{w[j]=C::from_polar(weight[j],angle[j]-slope/norm*(j as f32-24.));}
 }
 (w,score)
}
