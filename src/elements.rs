//! Classical (Keplerian) orbital elements and conversions to/from Cartesian
//! ECI state vectors.
//!
//! Angles are in radians, distances in kilometres. The conversions follow the
//! standard algorithms found in Vallado and Curtis: the state -> elements path
//! builds the angular-momentum, node and eccentricity vectors; the
//! elements -> state path evaluates the orbit in the perifocal (PQW) frame and
//! rotates it into ECI with the 3-1-3 (RAAN, inclination, argument-of-perigee)
//! rotation.

use crate::propagator::State;
use nalgebra::{Matrix3, Vector3};

/// Classical orbital elements.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Elements {
    /// Semi-major axis (km).
    pub a: f64,
    /// Eccentricity (dimensionless).
    pub e: f64,
    /// Inclination (rad), in `[0, pi]`.
    pub i: f64,
    /// Right ascension of the ascending node (rad), in `[0, 2pi)`.
    pub raan: f64,
    /// Argument of periapsis (rad), in `[0, 2pi)`.
    pub argp: f64,
    /// True anomaly (rad), in `[0, 2pi)`.
    pub nu: f64,
}

/// Orbital period of a closed orbit with semi-major axis `a`: `T = 2pi sqrt(a^3/mu)` (s).
pub fn period(a: f64, mu: f64) -> f64 {
    2.0 * std::f64::consts::PI * (a.powi(3) / mu).sqrt()
}

/// Small tolerance used to detect the circular / equatorial singular cases.
const SINGULAR_TOL: f64 = 1e-11;

impl Elements {
    /// Convert these elements into a Cartesian ECI [`State`].
    ///
    /// The orbit is first expressed in the perifocal frame,
    /// `r_pqw = p/(1 + e cos nu) [cos nu, sin nu, 0]` and
    /// `v_pqw = sqrt(mu/p) [-sin nu, e + cos nu, 0]` with `p = a(1 - e^2)`,
    /// then rotated into ECI by `Q = R3(-RAAN) R1(-i) R3(-argp)`.
    pub fn to_state(&self, mu: f64) -> State {
        let p = self.a * (1.0 - self.e * self.e);
        let (snu, cnu) = self.nu.sin_cos();

        let rmag = p / (1.0 + self.e * cnu);
        let r_pqw = Vector3::new(rmag * cnu, rmag * snu, 0.0);
        let sqrt_mu_p = (mu / p).sqrt();
        let v_pqw = Vector3::new(-sqrt_mu_p * snu, sqrt_mu_p * (self.e + cnu), 0.0);

        let q = pqw_to_eci(self.raan, self.i, self.argp);
        State {
            r: q * r_pqw,
            v: q * v_pqw,
        }
    }

    /// Recover classical elements from a Cartesian ECI [`State`].
    ///
    /// Builds the angular-momentum vector `h = r x v`, the node vector
    /// `n = k_hat x h`, and the eccentricity vector
    /// `e_vec = ((v^2 - mu/r) r - (r . v) v) / mu`, then extracts each element.
    /// Circular and equatorial degeneracies are handled by collapsing the
    /// undefined angle(s) to zero rather than returning `NaN`.
    pub fn from_state(state: &State, mu: f64) -> Elements {
        let r = state.r;
        let v = state.v;
        let rmag = r.norm();
        let vmag2 = v.norm_squared();

        let h = r.cross(&v);
        let hmag = h.norm();

        // Node vector points toward the ascending node (k_hat x h).
        let node = Vector3::new(-h.y, h.x, 0.0);
        let nmag = node.norm();

        // Eccentricity vector.
        let e_vec = ((vmag2 - mu / rmag) * r - r.dot(&v) * v) / mu;
        let e = e_vec.norm();

        // Semi-major axis from vis-viva energy.
        let energy = vmag2 / 2.0 - mu / rmag;
        let a = -mu / (2.0 * energy);

        // Inclination from the angular-momentum z-component.
        let i = (h.z / hmag).clamp(-1.0, 1.0).acos();

        // RAAN from the node vector.
        let raan = if nmag > SINGULAR_TOL {
            let mut raan = (node.x / nmag).clamp(-1.0, 1.0).acos();
            if node.y < 0.0 {
                raan = std::f64::consts::TAU - raan;
            }
            raan
        } else {
            0.0
        };

        // Argument of periapsis from node and eccentricity vectors.
        let argp = if nmag > SINGULAR_TOL && e > SINGULAR_TOL {
            let mut argp = (node.dot(&e_vec) / (nmag * e)).clamp(-1.0, 1.0).acos();
            if e_vec.z < 0.0 {
                argp = std::f64::consts::TAU - argp;
            }
            argp
        } else {
            0.0
        };

        // True anomaly from eccentricity and position vectors.
        let nu = if e > SINGULAR_TOL {
            let mut nu = (e_vec.dot(&r) / (e * rmag)).clamp(-1.0, 1.0).acos();
            if r.dot(&v) < 0.0 {
                nu = std::f64::consts::TAU - nu;
            }
            nu
        } else if nmag > SINGULAR_TOL {
            // Circular inclined orbit: use argument of latitude.
            let mut u = (node.dot(&r) / (nmag * rmag)).clamp(-1.0, 1.0).acos();
            if r.z < 0.0 {
                u = std::f64::consts::TAU - u;
            }
            u
        } else {
            // Circular equatorial orbit: use true longitude.
            let mut l = (r.x / rmag).clamp(-1.0, 1.0).acos();
            if r.y < 0.0 {
                l = std::f64::consts::TAU - l;
            }
            l
        };

        Elements {
            a,
            e,
            i,
            raan,
            argp,
            nu,
        }
    }

    /// Orbital period of this orbit (s).
    pub fn period(&self, mu: f64) -> f64 {
        period(self.a, mu)
    }
}

/// Free-function form of [`Elements::to_state`].
pub fn elements_to_state(el: &Elements, mu: f64) -> State {
    el.to_state(mu)
}

/// Free-function form of [`Elements::from_state`].
pub fn state_to_elements(state: &State, mu: f64) -> Elements {
    Elements::from_state(state, mu)
}

/// Rotation matrix from the perifocal (PQW) frame to ECI for the given
/// `raan`, inclination `i` and argument of periapsis `argp` (all radians).
///
/// This is the classical 3-1-3 direction-cosine matrix
/// `Q = R3(-RAAN) R1(-i) R3(-argp)`.
fn pqw_to_eci(raan: f64, i: f64, argp: f64) -> Matrix3<f64> {
    let (so, co) = raan.sin_cos();
    let (si, ci) = i.sin_cos();
    let (sw, cw) = argp.sin_cos();

    Matrix3::new(
        co * cw - so * sw * ci,
        -co * sw - so * cw * ci,
        so * si,
        so * cw + co * sw * ci,
        -so * sw + co * cw * ci,
        -co * si,
        sw * si,
        cw * si,
        ci,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::propagator::MU_EARTH;

    #[test]
    fn round_trip_elements_state() {
        let el = Elements {
            a: 7000.0,
            e: 0.05,
            i: 45.0_f64.to_radians(),
            raan: 30.0_f64.to_radians(),
            argp: 60.0_f64.to_radians(),
            nu: 120.0_f64.to_radians(),
        };
        let st = el.to_state(MU_EARTH);
        let el2 = Elements::from_state(&st, MU_EARTH);

        assert!((el.a - el2.a).abs() < 1e-6, "a mismatch");
        assert!((el.e - el2.e).abs() < 1e-9, "e mismatch");
        assert!((el.i - el2.i).abs() < 1e-9, "i mismatch");
        assert!((el.raan - el2.raan).abs() < 1e-9, "raan mismatch");
        assert!((el.argp - el2.argp).abs() < 1e-9, "argp mismatch");
        assert!((el.nu - el2.nu).abs() < 1e-9, "nu mismatch");
    }
}
