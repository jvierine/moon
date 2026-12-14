//! A shared normalized-Doppler layout for the strip focuser and inverse model.
use anyhow::{ensure, Result};

pub fn centers() -> Result<Vec<f64>> {
    let count = std::env::var("LUNAR_SECTOR_COUNT")
        .map(|s| s.parse::<usize>())
        .unwrap_or(Ok(9))?;
    ensure!((2..=99).contains(&count), "invalid Doppler sector count");
    Ok((0..count)
        .map(|i| -0.9 + 1.8 * i as f64 / (count - 1) as f64)
        .collect())
}

/// Require the complete observation bin to be inside both acceptance bounds.
pub fn accept_bin(center: f64, half_bin: f64, sector: f64, edge: f64, core: f64) -> bool {
    center.abs() + half_bin <= edge && (center - sector).abs() + half_bin <= core
}

pub fn observation_bounds() -> Result<(f64, f64)> {
    fn limit(name: &str, default: f64) -> Result<f64> {
        let value = std::env::var(name)
            .map(|s| s.parse::<f64>())
            .unwrap_or(Ok(default))?;
        ensure!(
            value.is_finite() && value > 0. && value <= 1.,
            "invalid {name}"
        );
        Ok(value)
    }
    Ok((
        limit("LUNAR_DOPPLER_EDGE", 0.94)?,
        limit("LUNAR_FOCUS_CORE", 0.055)?,
    ))
}

#[cfg(test)]
mod tests {
    use super::accept_bin;

    #[test]
    fn rejects_physical_edges_and_strip_shoulders_independently() {
        assert!(accept_bin(0.91, 0.002, 0.9, 0.94, 0.055));
        assert!(!accept_bin(0.939, 0.002, 0.9, 0.94, 0.055));
        assert!(!accept_bin(0.061, 0.002, 0., 0.94, 0.055));
    }
}
