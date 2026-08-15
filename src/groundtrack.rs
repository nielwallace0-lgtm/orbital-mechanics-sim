//! Sub-satellite ground-track computation: ECI -> ECEF -> geodetic latitude /
//! longitude.
//!
//! The Earth-centred inertial (ECI) frame is rotated into the Earth-centred
//! Earth-fixed (ECEF) frame by the Greenwich mean sidereal time (GMST), then
//! the ECEF position is converted to geodetic coordinates on the WGS84
//! ellipsoid using Bowring's closed-form method.

use crate::propagator::State;
use nalgebra::Vector3;

/// Earth's sidereal rotation rate (rad/s).
pub const EARTH_ROTATION_RATE: f64 = 7.292_115_9e-5;

/// WGS84 semi-major (equatorial) axis (km).
pub const WGS84_A: f64 = 6_378.137;
/// WGS84 flattening (dimensionless).
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;

/// A geodetic ground point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeoPoint {
    /// Geodetic latitude (degrees), in `[-90, 90]`.
    pub lat_deg: f64,
    /// Longitude (degrees), wrapped to `(-180, 180]`.
    pub lon_deg: f64,
    /// Height above the WGS84 ellipsoid (km).
    pub alt_km: f64,
}

/// Greenwich mean sidereal time (rad) after `seconds` have elapsed from an
/// epoch whose GMST is `gmst0` (rad).
pub fn gmst(seconds: f64, gmst0: f64) -> f64 {
    let theta = gmst0 + EARTH_ROTATION_RATE * seconds;
    theta.rem_euclid(std::f64::consts::TAU)
}

/// Rotate an ECI position vector into the ECEF frame given GMST `theta` (rad).
///
/// ECEF is ECI rotated by `-theta` about the z-axis:
/// `x' =  cos t * x + sin t * y`, `y' = -sin t * x + cos t * y`, `z' = z`.
pub fn eci_to_ecef(r_eci: &Vector3<f64>, theta: f64) -> Vector3<f64> {
    let (s, c) = theta.sin_cos();
    Vector3::new(
        c * r_eci.x + s * r_eci.y,
        -s * r_eci.x + c * r_eci.y,
        r_eci.z,
    )
}

/// Convert an ECEF position (km) to geodetic latitude/longitude/height on the
/// WGS84 ellipsoid using Bowring's method.
pub fn ecef_to_geodetic(r_ecef: &Vector3<f64>) -> GeoPoint {
    let a = WGS84_A;
    let f = WGS84_F;
    let b = a * (1.0 - f);
    let e2 = f * (2.0 - f); // first eccentricity squared
    let ep2 = (a * a - b * b) / (b * b); // second eccentricity squared

    let x = r_ecef.x;
    let y = r_ecef.y;
    let z = r_ecef.z;

    let lon = y.atan2(x);

    let p = (x * x + y * y).sqrt();
    // Bowring's auxiliary angle.
    let theta = (z * a).atan2(p * b);
    let (st, ct) = theta.sin_cos();

    let lat = (z + ep2 * b * st * st * st).atan2(p - e2 * a * ct * ct * ct);
    let (slat, clat) = lat.sin_cos();

    // Radius of curvature in the prime vertical.
    let n = a / (1.0 - e2 * slat * slat).sqrt();
    // Height: robust away from the poles; fall back to the polar form near them.
    let alt = if clat.abs() > 1e-6 {
        p / clat - n
    } else {
        z.abs() / slat.abs() - n * (1.0 - e2)
    };

    GeoPoint {
        lat_deg: lat.to_degrees(),
        lon_deg: wrap_longitude(lon.to_degrees()),
        alt_km: alt,
    }
}

/// Wrap a longitude in degrees to the range `(-180, 180]`.
fn wrap_longitude(lon_deg: f64) -> f64 {
    let mut l = (lon_deg + 180.0).rem_euclid(360.0) - 180.0;
    if l == -180.0 {
        l = 180.0;
    }
    l
}

/// Convert a single time-tagged ECI state into a geodetic ground point.
pub fn subpoint(time_s: f64, state: &State, gmst0: f64) -> GeoPoint {
    let theta = gmst(time_s, gmst0);
    let r_ecef = eci_to_ecef(&state.r, theta);
    ecef_to_geodetic(&r_ecef)
}

/// Build a full ground track from a time-tagged ephemeris.
///
/// `gmst0` is the Greenwich mean sidereal time (rad) at the ephemeris epoch
/// (`t = 0`); pass `0.0` if an absolute longitude reference is not required.
pub fn ground_track(ephemeris: &[(f64, State)], gmst0: f64) -> Vec<GeoPoint> {
    ephemeris
        .iter()
        .map(|(t, s)| subpoint(*t, s, gmst0))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn equatorial_point_has_zero_latitude() {
        // A point on the equator, on the x-axis, at epoch (theta = 0).
        let s = State {
            r: Vector3::new(WGS84_A + 500.0, 0.0, 0.0),
            v: Vector3::zeros(),
        };
        let gp = subpoint(0.0, &s, 0.0);
        assert!(gp.lat_deg.abs() < 1e-6, "lat = {}", gp.lat_deg);
        assert!(gp.lon_deg.abs() < 1e-6, "lon = {}", gp.lon_deg);
        assert!((gp.alt_km - 500.0).abs() < 1e-3, "alt = {}", gp.alt_km);
    }

    #[test]
    fn longitude_tracks_earth_rotation() {
        // After a quarter sidereal turn the sub-point longitude shifts west.
        let s = State {
            r: Vector3::new(WGS84_A + 500.0, 0.0, 0.0),
            v: Vector3::zeros(),
        };
        let quarter = std::f64::consts::FRAC_PI_2 / EARTH_ROTATION_RATE;
        let gp = subpoint(quarter, &s, 0.0);
        assert!((gp.lon_deg - (-90.0)).abs() < 1e-3, "lon = {}", gp.lon_deg);
    }
}
