        let field=hdf5::File::open("smooth-screen.h5")?;
        let sq=hdf5::File::open("squint-model.h5")?;
        let dd=rd(&sq,if cx<0.{"west_dynamic"}else{"east_dynamic"});
        let zone=if cx<0.{-92.}else{58.};
        let nodes:Vec<_>=(0..9).map(|i| {
            let x=(lon+6.*((i%3) as f64-1.)).clamp(zone,if cx<0.{-62.}else{82.});
            let y=(lat+6.*((i/3) as f64-1.)).clamp(-42.,42.);
            if name.starts_with('W'){rd(&field,&format!("gentle/W{x}_{y}"))}else{vec![0.;51]}
        }).collect();
