//! Impulsive manoeuvre planning: Hohmann transfers, simple plane changes, and
//! a combined Hohmann-plus-plane-change helper.
//!
//! All delta-v values are in km/s, radii and altitudes in km, times in seconds.
//! Velocities assume an inverse-square central field with gravitational
//! parameter `mu` (km^3 / s^2).

use std::f64::consts::PI;

/// Circular orbital speed at radius `r`: `v = sqrt(mu / r)` (km/s).
pub fn circular_speed(mu: f64, r: f64) -> f64 {
    (mu / r).sqrt()
}

/// Result of a two-burn Hohmann transfer between coplanar circular orbits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hohmann {
    /// First burn, raising periapsis-to-apoapsis onto the transfer ellipse (km/s).
    pub dv1: f64,
    /// Second burn, circularising at the destination radius (km/s).
    pub dv2: f64,
    /// Total impulsive budget `|dv1| + |dv2|` (km/s).
    pub total: f64,
    /// Time of flight along the transfer ellipse, i.e. half its period (s).
    pub transfer_time: f64,
}

/// Compute the Hohmann transfer between two circular orbits of radii `r1`
/// (initial) and `r2` (final).
///
/// ```text
/// dv1 = sqrt(mu/r1) * (sqrt(2 r2 / (r1 + r2)) - 1)
/// dv2 = sqrt(mu/r2) * (1 - sqrt(2 r1 / (r1 + r2)))
/// ```
///
/// The transfer ellipse has semi-major axis `a_t = (r1 + r2) / 2`, so the time
/// of flight is `pi * sqrt(a_t^3 / mu)`. Works for both raising (`r2 > r1`) and
/// lowering (`r2 < r1`) transfers; the magnitudes are returned in `total`.
pub fn hohmann(mu: f64, r1: f64, r2: f64) -> Hohmann {
    let sum = r1 + r2;
    let dv1 = (mu / r1).sqrt() * ((2.0 * r2 / sum).sqrt() - 1.0);
    let dv2 = (mu / r2).sqrt() * (1.0 - (2.0 * r1 / sum).sqrt());
    let a_t = sum / 2.0;
    let transfer_time = PI * (a_t.powi(3) / mu).sqrt();
    Hohmann {
        dv1,
        dv2,
        total: dv1.abs() + dv2.abs(),
        transfer_time,
    }
}

/// Delta-v (km/s) for a pure plane change of angle `d_theta` (rad) performed on
/// a circular orbit of radius `r`.
///
/// For an isosceles velocity triangle with equal speeds `v = sqrt(mu/r)`,
/// `dv = 2 v sin(d_theta / 2)`.
pub fn plane_change(mu: f64, r: f64, d_theta: f64) -> f64 {
    let v = circular_speed(mu, r);
    2.0 * v * (d_theta / 2.0).sin()
}

/// Result of a Hohmann transfer that also rotates the orbital plane by
/// `d_theta`, with the inclination change folded into the second (apoapsis)
/// burn where it is cheapest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CombinedTransfer {
    /// First burn (km/s), identical to the coplanar Hohmann first burn.
    pub dv1: f64,
    /// Second burn (km/s), a vector combination of the circularisation burn and
    /// the plane rotation, applied at apoapsis where the speed is lowest.
    pub dv2: f64,
    /// Total impulsive budget (km/s).
    pub total: f64,
    /// Time of flight along the transfer ellipse (s).
    pub transfer_time: f64,
}

/// Hohmann transfer from circular radius `r1` to circular radius `r2`, combining
/// the entire plane change `d_theta` (rad) with the apoapsis (second) burn.
///
/// Performing the plane change at the higher, slower apoapsis minimises its
/// cost. The combined burn uses the law of cosines on the velocity triangle:
/// `dv2 = sqrt(v_a^2 + v_c2^2 - 2 v_a v_c2 cos(d_theta))`, where `v_a` is the
/// transfer-ellipse speed at apoapsis and `v_c2` is the destination circular
/// speed.
pub fn hohmann_with_plane_change(mu: f64, r1: f64, r2: f64, d_theta: f64) -> CombinedTransfer {
    let sum = r1 + r2;
    let a_t = sum / 2.0;

    // First burn: identical to the coplanar case.
    let dv1 = (mu / r1).sqrt() * ((2.0 * r2 / sum).sqrt() - 1.0);

    // Speed on the transfer ellipse at apoapsis (radius r2), from vis-viva.
    let v_a = (mu * (2.0 / r2 - 1.0 / a_t)).sqrt();
    // Destination circular speed.
    let v_c2 = circular_speed(mu, r2);

    // Combined circularise + rotate burn via the law of cosines.
    let dv2 = (v_a * v_a + v_c2 * v_c2 - 2.0 * v_a * v_c2 * d_theta.cos()).sqrt();

    let transfer_time = PI * (a_t.powi(3) / mu).sqrt();
    CombinedTransfer {
        dv1,
        dv2,
        total: dv1.abs() + dv2,
        transfer_time,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::propagator::{MU_EARTH, R_EARTH};

    #[test]
    fn hohmann_leo_to_geo_budget() {
        let r1 = R_EARTH + 400.0; // ~400 km LEO
        let r2 = R_EARTH + 35_786.0; // GEO
        let h = hohmann(MU_EARTH, r1, r2);
        // Classic textbook result is ~3.9 km/s.
        assert!(
            (h.total - 3.9).abs() < 0.1,
            "LEO->GEO total dv = {} km/s",
            h.total
        );
    }

    #[test]
    fn plane_change_quarter_turn() {
        let r = R_EARTH + 500.0;
        let v = circular_speed(MU_EARTH, r);
        let dv = plane_change(MU_EARTH, r, 90.0_f64.to_radians());
        // 2 v sin(45) = v sqrt(2)
        assert!((dv - v * 2.0_f64.sqrt()).abs() < 1e-9);
    }

    #[test]
    fn combined_cheaper_than_separate() {
        let r1 = R_EARTH + 400.0;
        let r2 = R_EARTH + 35_786.0;
        let d_theta = 28.5_f64.to_radians();
        let combined = hohmann_with_plane_change(MU_EARTH, r1, r2, d_theta);
        let coplanar = hohmann(MU_EARTH, r1, r2);
        let separate = coplanar.total + plane_change(MU_EARTH, r2, d_theta);
        assert!(
            combined.total < separate,
            "combined {} should beat separate {}",
            combined.total,
            separate
        );
    }
}
