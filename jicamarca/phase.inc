        let mut solution=rd(&fold,if cx<0.{"west_1_255"}else{"east_1_255"});
        for i in 1..solution.len(){solution[i]=solution[i-1]+(solution[i]-solution[i-1]+PI).rem_euclid(TAU)-PI;}
        let screen:Vec<_>=(0..N).map(|t|interp(&solution,(t as f64-7.5)/16.)).collect();
