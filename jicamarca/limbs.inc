    let fold=hdf5::File::open("fold.h5")?;
    for (name,lon,lat) in [-92f64,-86.,-80.,-74.,-68.,-62.,58.,64.,70.,76.,82.].into_iter().flat_map(|x|(-7..=7).map(move |i|{let y=i as f64*6.;(format!("W{x}_{y}"),x,y)})).chain([("Hausen".to_string(),-88.9,-65.5),("Pythagoras".to_string(),-62.9759,63.6814)]){
