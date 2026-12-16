        let along=cx*VX+cy*VY;
        let side=cy*VX-cx*VY;
        let delta=(15.-12.*along-3.*side)*1000.;
        let rate=dot(dir[MID+100],ex)*VX+dot(dir[MID+100],ey)*VY;
        let ramp=2.*TAU*delta*rate/(100.*W);
        let mut rows=vec![[[C::default();M];2];SIZE*SIZE];
        let focus=|i:usize|{
