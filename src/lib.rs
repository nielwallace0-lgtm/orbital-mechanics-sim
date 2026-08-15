//! orbital-mechanics-sim — a high-precision Earth-orbit propagator and
//! impulsive manoeuvre planner.
//!
//! The crate is organised into four modules:
//!
//! - [`propagator`]: RK4 numerical integration of the ECI equations of motion
//!   with selectable two-body / `J2` / `J2`+`J4` gravity.
//! - [`elements`]: classical orbital elements and their conversions to and from
//!   Cartesian state vectors.
//! - [`maneuver`]: impulsive manoeuvre planning (Hohmann transfers, plane
//!   changes, and a combined helper).
//! - [`groundtrack`]: ECI -> ECEF -> geodetic sub-satellite ground tracks.
//!
//! All quantities use kilometres, kilometres per second, seconds and radians.

pub mod elements;
pub mod groundtrack;
pub mod maneuver;
pub mod propagator;
