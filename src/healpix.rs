//! HEALPix equal-area sphere pixelisation, RING scheme (Gorski et al. 2005, ApJ 622, 759).
//! 12 N_side^2 pixels of equal area; pixel centres lie on 4 N_side - 1 rings of constant z.
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Number of pixels for N_side.
pub fn npix(nside: u64) -> u64 {
    12 * nside * nside
}

/// RING pixel containing the direction with z = cos(colatitude) and longitude phi (radians).
pub fn ang2pix(nside: u64, z: f64, phi: f64) -> u64 {
    let ns = nside as f64;
    let za = z.abs();
    let tt = (phi.rem_euclid(TAU)) / FRAC_PI_2; // in [0, 4)
    let ncap = 2 * nside * (nside - 1);
    if za <= 2. / 3. {
        let t1 = ns * (0.5 + tt);
        let t2 = ns * z * 0.75;
        let jp = (t1 - t2).floor() as i64;
        let jm = (t1 + t2).floor() as i64;
        let ir = nside as i64 + 1 + jp - jm; // 1 .. 2 nside + 1
        let kshift = 1 - (ir & 1);
        let ip = ((jp + jm - nside as i64 + kshift + 1) / 2).rem_euclid(4 * nside as i64);
        ncap + (ir as u64 - 1) * 4 * nside + ip as u64
    } else {
        let tp = tt - tt.floor();
        let tmp = ns * (3. * (1. - za)).sqrt();
        let jp = (tp * tmp).floor() as i64;
        let jm = ((1. - tp) * tmp).floor() as i64;
        let ir = (jp + jm + 1) as u64; // ring from the nearest pole
        let ip = ((tt * ir as f64).floor() as i64).rem_euclid(4 * ir as i64) as u64;
        if z > 0. {
            2 * ir * (ir - 1) + ip
        } else {
            npix(nside) - 2 * ir * (ir + 1) + ip
        }
    }
}

fn isqrt(v: u64) -> u64 {
    let mut r = (v as f64).sqrt() as u64;
    while r * r > v {
        r -= 1;
    }
    while (r + 1) * (r + 1) <= v {
        r += 1;
    }
    r
}

/// Centre of RING pixel p as (z, phi).
pub fn pix2ang(nside: u64, p: u64) -> (f64, f64) {
    let np = npix(nside);
    let ncap = 2 * nside * (nside - 1);
    let fact2 = 4. / np as f64;
    if p < ncap {
        let iring = (1 + isqrt(1 + 2 * p)) >> 1;
        let iphi = p + 1 - 2 * iring * (iring - 1);
        let z = 1. - (iring * iring) as f64 * fact2;
        (z, (iphi as f64 - 0.5) * FRAC_PI_2 / iring as f64)
    } else if p < np - ncap {
        let ip = p - ncap;
        let iring = ip / (4 * nside) + nside;
        let iphi = ip % (4 * nside) + 1;
        let fodd = if (iring + nside) & 1 == 1 { 1. } else { 0.5 };
        let fact1 = 2. / (3. * nside as f64);
        let z = (2. * nside as f64 - iring as f64) * fact1;
        (z, (iphi as f64 - fodd) * PI / (2. * nside as f64))
    } else {
        let ip = np - p;
        let iring = (1 + isqrt(2 * ip - 1)) >> 1;
        let iphi = 4 * iring + 1 - (ip - 2 * iring * (iring - 1));
        let z = -1. + (iring * iring) as f64 * fact2;
        (z, (iphi as f64 - 0.5) * FRAC_PI_2 / iring as f64)
    }
}

/// Pixel of a unit (or any non-zero) vector.
pub fn vec2pix(nside: u64, v: [f64; 3]) -> u64 {
    let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    ang2pix(nside, (v[2] / r).clamp(-1., 1.), v[1].atan2(v[0]))
}

/// Unit vector of the centre of pixel p.
pub fn pix2vec(nside: u64, p: u64) -> [f64; 3] {
    let (z, phi) = pix2ang(nside, p);
    let s = (1. - z * z).max(0.).sqrt();
    [s * phi.cos(), s * phi.sin(), z]
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn centres_map_back_to_their_pixels() {
        for nside in [1u64, 2, 4, 8, 64] {
            for p in 0..npix(nside) {
                let (z, phi) = pix2ang(nside, p);
                assert_eq!(ang2pix(nside, z, phi), p, "nside {nside} pixel {p}");
            }
        }
    }
    #[test]
    fn equal_counts_on_random_directions() {
        // Pixels are equal-area: a dense regular sampling in (z, phi) hits every pixel about equally.
        let nside = 4;
        let mut count = vec![0usize; npix(nside) as usize];
        let n = 2000;
        for i in 0..n {
            for j in 0..n {
                let z = -1. + 2. * (i as f64 + 0.5) / n as f64;
                let phi = TAU * (j as f64 + 0.5) / n as f64;
                count[ang2pix(nside, z, phi) as usize] += 1;
            }
        }
        let mean = (n * n) as f64 / npix(nside) as f64;
        for c in count {
            assert!((c as f64 / mean - 1.).abs() < 0.01, "count {c} vs {mean}");
        }
    }
}
