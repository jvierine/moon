        let fitted=hdf5::File::open("fold.h5")?;
        let other=if sign>0.{"east"}else{"west"};
        let sol=|s:&str|rd(&fitted,&format!("{s}_1_255")).into_iter().map(cis).collect::<Vec<_>>();
        let mut ax=Axes::new([-32.,32.],[-10.,16.],"Offset from predicted edge (mHz)","Relative power (dB)");
        ax.xticks=vec![-30.,-20.,-10.,0.,10.,20.,30.];ax.yticks=vec![-10.,-5.,0.,5.,10.,15.];
        let mut panel=Panel::new(Rect::new(23.,if sign>0.{17.}else{93.},150.,57.),ax);
        let fft=planner.plan_fft_forward(2048);
        for (label,w) in [("Spatial prior",base.clone()),("Opposite limb",sol(other)),("Local fit",sol(name))]{
        let mut spec=vec![0.;2048];
        for (g,a) in rows.iter().enumerate(){
        if (g/12)%2==0{continue}
        let mut q=vec![C::default();2048];
        for i in 0..K{q[i]=a[i]*w[i];}fft.process(&mut q);
        for (s,b)in spec.iter_mut().zip(q){*s+=b.norm_sqr()as f64/(264.*255.);}
        }
        let points:Vec<_>=(-320..=320).map(|i:i32|[i as f64*1000./(2048.*4.992),10.*spec[i.rem_euclid(2048)as usize].log10()]).collect();
        let peak=points.iter().max_by(|a,b|a[1].total_cmp(&b[1])).unwrap();
        println!("{name} {label} peak {peak:.3?}");
        panel.plot(points,label);
        }
        if sign>0.{if let Some(l)=panel.legend.as_mut(){l.position=LegendPosition::OutsideAboveCenter;}}else{panel.legend=None;}
        panel.labels.push(Label::new(if sign>0.{"West"}else{"East"},154.,if sign>0.{25.}else{101.}));
        fig.panels.push(panel);
