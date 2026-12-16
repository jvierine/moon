    let ph=hdf5::File::open("patch-fit.h5")?;
    let mut acc=vec![[0f32;2];w*w/2];
    for name in ph.member_names()?{
        let h=ph.group(&name)?;
        let pos=h.dataset("center")?.read_raw::<f64>()?;
        let scores=h.dataset("scores")?.read_raw::<f64>()?;
        let quality=smooth((scores[3]/scores[1]-1.)/0.06);
        let a=h.dataset("pol")?.read_raw::<f32>()?;
        let raw:Vec<_>=a.chunks_exact(2).map(|q|q[0]+quality*(q[1]-q[0])).collect();
        let bright=blur(&raw,161,0.95,0.95,false);
        let p=Grid{w:161,p:vec![bright;4]};
        let (sb,cb)=pos[1].to_radians().sin_cos();
        let mut points=vec![];
        let mut ratios=vec![];
        for j in 0..5760usize{
            let lat=90.-(j as f64+0.5)/32.;
            if (lat-pos[1]).abs()>4.1{continue}
            let (s,c)=lat.to_radians().sin_cos();
            for i in 0..w{
                let lon=(i as f64+0.5)/32.-180.;
                let dl=(lon-pos[0]).to_radians();
                if dl.abs()>0.6{continue}
                let u=c*dl.sin()*R/1.5;
                let v=(s*cb-c*sb*dl.cos())*R/1.5;
                let rad=u.hypot(v);
                if rad>=79.{continue}
                let k=j*w+i;
                if grid[k][4]==0.{continue}
                let z=s*B.sin()+c*B.cos()*(lon.to_radians()-L).cos();
                let a=(100.*z-0.5).max(7.5);
                let bg=law[a as usize][0]*(1.-a.fract())+law[a as usize+1][0]*a.fract();
                let val=p.get(u+80.,v+80.)[0]/bg as f32;
                if !val.is_finite(){continue}
                if val>0.&&grid[k][0]>0.{ratios.push(grid[k][0]/val)}
                points.push((k,val,smooth((79.-rad)/24.)));
            }
        }
        if ratios.len()<500{continue}
        ratios.sort_by(f32::total_cmp);
        let scale=ratios[ratios.len()/2];
        println!("{name} scale {scale:.2} quality {quality:.2}");
        for(k,val,wt) in points{
            let wt=wt*(0.55+0.35*quality);
            acc[k][0]+=wt*val*scale;
            acc[k][1]+=wt;
        }
    }
    for (a,[p,n]) in grid.iter_mut().zip(acc){if n>0.{a[0]+=(p/n-a[0])*n.min(0.95);}}
