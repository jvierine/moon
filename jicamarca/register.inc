            // Empirical tie offsets in km along Doppler and line of sight.
            let along=x*VX+y*VY;
            let side=y*VX-x*VY;
            let taper=smooth((side.abs()-0.09)/0.19) as f64*smooth((z-Q)/0.045) as f64;
            let old=along-taper*(15.0-10.0*along-3.0*side)/R;
            let z=z-taper*1.2/R;
            let side=side.signum()*(1.-old*old-z*z).max(0.).sqrt();
            let (x,y)=(old*VX-side*VY,old*VY+side*VX);
