            let lon0=loc[1].atan2(loc[0]).to_degrees();
            let lat0=loc[2].asin().to_degrees();
            let u=(1.+(lon0-lon)/6.).clamp(0.,1.99999);let v0=(1.+(lat0-lat)/6.).clamp(0.,1.99999);
            let idx=u as usize+3*v0 as usize;
            let gate=222.8+((r[MID]*r[MID]+h*h-2.*r[MID]*h*z).sqrt()-r[MID]+R)/D;
            let bin=((gate-343.5)/108.).clamp(0.,8.9999);
            let taper=(x*VX+y*VY).abs().min(1.);
            let mut aphase=C::default();let mut bphase=C::default();
            for t in 0..4080 {
                if t%80==0{
                    let j=t/80;
                    let a=|k:usize|nodes[k][j]*(1.-u.fract())+nodes[k+1][j]*u.fract();
                    let extra=a(idx)*(1.-v0.fract())+a(idx+3)*v0.fract();
                    let b=|k:usize|interp(&dd[17*k..17*k+17],(j as f64-1.)/3.);
                    let diff=0.7*taper*(b(bin as usize)*(1.-bin.fract())+b(bin as usize+1)*bin.fract());
                    aphase=cis(extra-0.5*diff);
                    bphase=cis(extra+0.5*diff);
                }
