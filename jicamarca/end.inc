                sums[0][t/80]+=a;sums[1][t/80]+=b;
            }
            sums
        };
        std::thread::scope(|scope|{for(j,c)in rows.chunks_mut(2400).enumerate(){let func=&focus;scope.spawn(move||{for(i,p)in c.iter_mut().enumerate(){*p=func(2400*j+i);}});}});
        let weights:Vec<f32>=rd(&h,"disk_power_ratio").iter().map(|v|((v-1.).max(0.)/v).sqrt() as f32).collect();
        let baseline:Block=std::array::from_fn(|j|C::new(weights[j],0.));
        let alpha=cis(-(0.441*along/rr-0.037));
        let train:Vec<Block>=rows.iter().map(|s|std::array::from_fn(|j|s[0][j]*alpha-s[1][j]*cis(-half))).collect();
        let (best,score)=fit(&train,&weights);
        println!("{name} gain {:.3} check {:.3}",score[2]/score[0],score[3]/score[1]);
        let mut pixels=vec![];
        for(i,s)in rows.iter().enumerate(){
        let (half,alpha,area)=geometry(i);
        for w in [&baseline,&best]{
        let [a,b]=std::array::from_fn(|k|s[k].iter().zip(w).map(|(a,b)|a*b).sum::<C>());
        let en=weights.iter().map(|q|q*q).sum::<f32>()*80.;
        let ab=a*b.conj()*alpha/en;
        let total=((a.norm_sqr()+b.norm_sqr())/en-0.03025748)*0.5;
        let c=half.cos()as f32;
        pixels.push(if half.sin().abs()<0.14||a.norm_sqr()==0.{f32::NAN}else{0.5*((total+c*ab.re)/(1.+c*c)+ab.im/half.sin()as f32)*area as f32});
        }}
        let g=out.create_group(name)?;
        g.new_dataset::<f32>().shape([SIZE,SIZE,2]).create("pol")?.write_raw(&pixels)?;
        g.new_dataset_builder().with_data(&score).create("scores")?;
        g.new_dataset_builder().with_data(&best.map(|z|z.arg())).create("phase")?;
        g.new_dataset_builder().with_data(&[lon,lat]).create("center")?;
        out.flush()?;
    } Ok(())
}
