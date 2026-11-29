//! Hermite interpolation of the supplied measured angular law in log power.
pub fn law(theta: f64, db: &[f64]) -> f64 {
    let t = theta.clamp(0., 90.);
    let v = if t < 3.5 {
        let y = db[3];
        let slope = (db[4] - db[2]) / 2.;
        y + slope * (t * t - 3.5f64.powi(2)) / 7.
    } else {
        let q = t - 0.5;
        let i = (q.floor() as usize).min(db.len() - 2);
        let f = q - i as f64;
        let m0 = if i == 0 {
            db[1] - db[0]
        } else {
            (db[i + 1] - db[i - 1]) / 2.
        };
        let m1 = if i + 2 == db.len() {
            db[i + 1] - db[i]
        } else {
            (db[i + 2] - db[i]) / 2.
        };
        (2. * f.powi(3) - 3. * f * f + 1.) * db[i]
            + (f.powi(3) - 2. * f * f + f) * m0
            + (-2. * f.powi(3) + 3. * f * f) * db[i + 1]
            + (f.powi(3) - f * f) * m1
    };
    10f64.powf(v / 10.)
}
