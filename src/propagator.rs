//! Numerical orbit propagator.
//!
//! Integrates the Earth-centered inertial (ECI) equations of motion for a
//! point mass under Earth gravity, optionally including the dominant zonal
//! harmonic perturbations `J2` and `J4`. Integration uses a classical
//! fixed-step Runge-Kutta 4th-order (RK4) scheme applied to the 6-element
//! state `[r, v]`.
//!
//! All quantities are expressed in kilometres and kilometres per second.

use nalgebra::Vector3;

/// Standard gravitational parameter of Earth, `GM` (km^3 / s^2).
pub const MU_EARTH: f64 = 398_600.4418;

/// Equatorial radius of Earth (km). WGS84 semi-major axis.
pub const R_EARTH: f64 = 6_378.137;

/// Second zonal harmonic coefficient (dimensionless, unnormalised).
pub const J2: f64 = 1.082_626_68e-3;

/// Fourth zonal harmonic coefficient (dimensionless, unnormalised).
pub const J4: f64 = -1.619_96e-6;

/// Cartesian ECI state vector: position `r` (km) and velocity `v` (km/s).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct State {
    /// Position in the ECI frame (km).
    pub r: Vector3<f64>,
    /// Velocity in the ECI frame (km/s).
    pub v: Vector3<f64>,
}

impl State {
    /// Construct a state from raw position and velocity components (km, km/s).
    pub fn new(r: Vector3<f64>, v: Vector3<f64>) -> Self {
        State { r, v }
    }

    /// Specific orbital energy `epsilon = v^2/2 - mu/r` (km^2 / s^2).
    ///
    /// This is a conserved quantity for the unperturbed two-body problem and
    /// is therefore a convenient integration-accuracy diagnostic.
    pub fn specific_energy(&self, mu: f64) -> f64 {
        let speed2 = self.v.norm_squared();
        speed2 / 2.0 - mu / self.r.norm()
    }

    /// Specific angular momentum vector `h = r x v` (km^2 / s).
    pub fn angular_momentum(&self) -> Vector3<f64> {
        self.r.cross(&self.v)
    }
}

/// Selects which gravitational terms contribute to the acceleration.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ForceModel {
    /// Ideal point-mass Keplerian gravity only.
    TwoBody,
    /// Two-body gravity plus the `J2` oblateness perturbation.
    J2,
    /// Two-body gravity plus the `J2` and `J4` zonal perturbations.
    J2J4,
}

/// Configurable propagator. Holds the gravity-field constants so that the
/// same integrator can be re-used for other central bodies if desired.
#[derive(Debug, Clone, Copy)]
pub struct Propagator {
    /// Gravitational parameter `mu` (km^3 / s^2).
    pub mu: f64,
    /// Reference (equatorial) radius used by the harmonic expansion (km).
    pub r_ref: f64,
    /// Second zonal harmonic coefficient.
    pub j2: f64,
    /// Fourth zonal harmonic coefficient.
    pub j4: f64,
}

impl Default for Propagator {
    fn default() -> Self {
        Propagator {
            mu: MU_EARTH,
            r_ref: R_EARTH,
            j2: J2,
            j4: J4,
        }
    }
}

impl Propagator {
    /// Create a propagator with Earth gravity constants.
    pub fn earth() -> Self {
        Propagator::default()
    }

    /// Newtonian two-body acceleration `a = -mu * r / |r|^3` (km/s^2).
    fn two_body_accel(&self, r: &Vector3<f64>) -> Vector3<f64> {
        let rn = r.norm();
        (-self.mu / (rn * rn * rn)) * (*r)
    }

    /// Acceleration from the `J2` zonal harmonic in the ECI frame (km/s^2).
    ///
    /// Using the standard closed form (e.g. Vallado, *Fundamentals of
    /// Astrodynamics and Applications*) with `k = -3/2 * J2 * mu * Re^2 / r^5`:
    ///
    /// ```text
    /// a_x = k * x * (1 - 5 z^2 / r^2)
    /// a_y = k * y * (1 - 5 z^2 / r^2)
    /// a_z = k * z * (3 - 5 z^2 / r^2)
    /// ```
    fn j2_accel(&self, r: &Vector3<f64>) -> Vector3<f64> {
        let r2 = r.norm_squared();
        let rn = r2.sqrt();
        let r5 = r2 * r2 * rn;
        let z2_over_r2 = (r.z * r.z) / r2;

        let k = -1.5 * self.j2 * self.mu * self.r_ref * self.r_ref / r5;
        Vector3::new(
            k * r.x * (1.0 - 5.0 * z2_over_r2),
            k * r.y * (1.0 - 5.0 * z2_over_r2),
            k * r.z * (3.0 - 5.0 * z2_over_r2),
        )
    }

    /// Acceleration from the `J4` zonal harmonic in the ECI frame (km/s^2).
    ///
    /// Derived from the gradient of the fourth-degree zonal term of the
    /// geopotential, `U_4 = -mu/r * J4 * (Re/r)^4 * P_4(sin phi)` with
    /// `P_4(u) = (35 u^4 - 30 u^2 + 3) / 8` and `sin phi = z / r`. The
    /// resulting Cartesian components (cf. Curtis, *Orbital Mechanics for
    /// Engineering Students*, zonal-harmonic appendix) are:
    ///
    /// ```text
    /// c   = (15/8) * J4 * mu * Re^4 / r^7
    /// a_x = c * x * (1 - 14 (z/r)^2 + 21 (z/r)^4)
    /// a_y = c * y * (1 - 14 (z/r)^2 + 21 (z/r)^4)
    /// a_z = c * z * (5 - (70/3)(z/r)^2 + 21 (z/r)^4)
    /// ```
    fn j4_accel(&self, r: &Vector3<f64>) -> Vector3<f64> {
        let r2 = r.norm_squared();
        let rn = r2.sqrt();
        let r7 = r2 * r2 * r2 * rn;
        let zr2 = (r.z * r.z) / r2;
        let zr4 = zr2 * zr2;

        let c = (15.0 / 8.0) * self.j4 * self.mu * self.r_ref.powi(4) / r7;
        let lateral = 1.0 - 14.0 * zr2 + 21.0 * zr4;
        Vector3::new(
            c * r.x * lateral,
            c * r.y * lateral,
            c * r.z * (5.0 - (70.0 / 3.0) * zr2 + 21.0 * zr4),
        )
    }

    /// Total gravitational acceleration at position `r` for the given model.
    pub fn acceleration(&self, r: &Vector3<f64>, model: ForceModel) -> Vector3<f64> {
        let mut a = self.two_body_accel(r);
        match model {
            ForceModel::TwoBody => {}
            ForceModel::J2 => a += self.j2_accel(r),
            ForceModel::J2J4 => {
                a += self.j2_accel(r);
                a += self.j4_accel(r);
            }
        }
        a
    }

    /// Time derivative of the state: `d/dt [r, v] = [v, a(r)]`.
    fn derivative(&self, s: &State, model: ForceModel) -> State {
        State {
            r: s.v,
            v: self.acceleration(&s.r, model),
        }
    }

    /// Advance the state by one fixed RK4 step of length `dt` seconds.
    pub fn step(&self, state: &State, dt: f64, model: ForceModel) -> State {
        // k1
        let k1 = self.derivative(state, model);
        // k2 at the midpoint using k1
        let s2 = State {
            r: state.r + k1.r * (dt / 2.0),
            v: state.v + k1.v * (dt / 2.0),
        };
        let k2 = self.derivative(&s2, model);
        // k3 at the midpoint using k2
        let s3 = State {
            r: state.r + k2.r * (dt / 2.0),
            v: state.v + k2.v * (dt / 2.0),
        };
        let k3 = self.derivative(&s3, model);
        // k4 at the endpoint using k3
        let s4 = State {
            r: state.r + k3.r * dt,
            v: state.v + k3.v * dt,
        };
        let k4 = self.derivative(&s4, model);

        let sixth = dt / 6.0;
        State {
            r: state.r + sixth * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r),
            v: state.v + sixth * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v),
        }
    }

    /// Propagate `state0` forward, returning a time-tagged ephemeris.
    ///
    /// The returned vector has `steps + 1` entries beginning at `t = 0`
    /// (the initial state) and advancing by `dt` seconds each step.
    pub fn propagate(
        &self,
        state0: &State,
        dt: f64,
        steps: usize,
        model: ForceModel,
    ) -> Vec<(f64, State)> {
        let mut ephemeris = Vec::with_capacity(steps + 1);
        let mut t = 0.0;
        let mut s = *state0;
        ephemeris.push((t, s));
        for _ in 0..steps {
            s = self.step(&s, dt, model);
            t += dt;
            ephemeris.push((t, s));
        }
        ephemeris
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::elements::Elements;

    /// A circular LEO at ~400 km altitude, inclination 51.6 deg.
    fn iss_like() -> State {
        let el = Elements {
            a: R_EARTH + 400.0,
            e: 0.0,
            i: 51.6_f64.to_radians(),
            raan: 0.0,
            argp: 0.0,
            nu: 0.0,
        };
        el.to_state(MU_EARTH)
    }

    #[test]
    fn two_body_conserves_energy() {
        let prop = Propagator::earth();
        let s0 = iss_like();
        let e0 = s0.specific_energy(MU_EARTH);
        // One full period, ~60 s steps.
        let period = crate::elements::period(R_EARTH + 400.0, MU_EARTH);
        let steps = 600usize;
        let dt = period / steps as f64;
        let eph = prop.propagate(&s0, dt, steps, ForceModel::TwoBody);
        let e1 = eph.last().unwrap().1.specific_energy(MU_EARTH);
        let rel = ((e1 - e0) / e0).abs();
        assert!(rel < 1e-6, "energy drift too large: {rel:e}");
    }

    #[test]
    fn j2_perturbation_is_nonzero() {
        let prop = Propagator::earth();
        let r = Vector3::new(R_EARTH + 500.0, 1000.0, 2000.0);
        let a2 = prop.j2_accel(&r);
        assert!(a2.norm() > 0.0);
    }
}
