//! End-to-end integration tests exercising the public API of
//! `orbital-mechanics-sim`.

use orbital_mechanics_sim::elements::{period, Elements};
use orbital_mechanics_sim::maneuver::{hohmann, plane_change};
use orbital_mechanics_sim::propagator::{ForceModel, Propagator, State, MU_EARTH, R_EARTH};

/// Build a circular LEO at the given altitude (km) and inclination (deg).
fn circular_leo(alt_km: f64, inc_deg: f64) -> (Elements, State) {
    let el = Elements {
        a: R_EARTH + alt_km,
        e: 0.0,
        i: inc_deg.to_radians(),
        raan: 0.0,
        argp: 0.0,
        nu: 0.0,
    };
    let st = el.to_state(MU_EARTH);
    (el, st)
}

/// Normalise an angle difference (deg) to the range (-180, 180].
fn norm_deg(mut d: f64) -> f64 {
    d = (d + 180.0).rem_euclid(360.0) - 180.0;
    if d == -180.0 {
        d = 180.0;
    }
    d
}

#[test]
fn two_body_energy_is_conserved() {
    let prop = Propagator::earth();
    let (el, s0) = circular_leo(400.0, 51.6);
    let e0 = s0.specific_energy(MU_EARTH);

    let t = period(el.a, MU_EARTH);
    let steps = 1000usize;
    let dt = t / steps as f64;
    let eph = prop.propagate(&s0, dt, steps, ForceModel::TwoBody);
    let e1 = eph.last().expect("non-empty ephemeris").1.specific_energy(MU_EARTH);

    let rel = ((e1 - e0) / e0).abs();
    assert!(rel < 1e-6, "relative energy drift {rel:e} exceeds 1e-6");
}

#[test]
fn circular_orbit_returns_after_one_period() {
    let prop = Propagator::earth();
    let (el, s0) = circular_leo(500.0, 0.0);
    let t = period(el.a, MU_EARTH);
    let steps = 2000usize;
    let dt = t / steps as f64;
    let eph = prop.propagate(&s0, dt, steps, ForceModel::TwoBody);
    let s_end = eph.last().expect("non-empty ephemeris").1;

    let pos_err = (s_end.r - s0.r).norm();
    let vel_err = (s_end.v - s0.v).norm();
    // After exactly one period the orbit should close to within a few metres.
    assert!(pos_err < 0.05, "position closure error {pos_err} km");
    assert!(vel_err < 1e-4, "velocity closure error {vel_err} km/s");
}

#[test]
fn hohmann_leo_to_geo_is_about_3_9_km_s() {
    let r1 = R_EARTH + 400.0;
    let r2 = R_EARTH + 35_786.0;
    let h = hohmann(MU_EARTH, r1, r2);
    assert!(
        (h.total - 3.9).abs() < 0.1,
        "LEO->GEO total dv {} km/s not within 0.1 of 3.9",
        h.total
    );
    // Sanity: both burns positive (raising transfer) and time of flight ~5.3 h.
    assert!(h.dv1 > 0.0 && h.dv2 > 0.0);
    assert!((h.transfer_time / 3600.0 - 5.27).abs() < 0.2);
}

#[test]
fn plane_change_matches_closed_form() {
    let r = R_EARTH + 700.0;
    let v = (MU_EARTH / r).sqrt();
    let dv = plane_change(MU_EARTH, r, 30.0_f64.to_radians());
    let expected = 2.0 * v * (15.0_f64.to_radians()).sin();
    assert!((dv - expected).abs() < 1e-12);
}

#[test]
fn elements_state_round_trip() {
    let cases = [
        Elements {
            a: 6878.0,
            e: 0.001,
            i: 51.6_f64.to_radians(),
            raan: 247.0_f64.to_radians(),
            argp: 130.0_f64.to_radians(),
            nu: 12.0_f64.to_radians(),
        },
        Elements {
            a: 26_560.0,
            e: 0.74,
            i: 63.4_f64.to_radians(),
            raan: 90.0_f64.to_radians(),
            argp: 270.0_f64.to_radians(),
            nu: 200.0_f64.to_radians(),
        },
    ];

    for el in cases {
        let st = el.to_state(MU_EARTH);
        let back = Elements::from_state(&st, MU_EARTH);
        assert!((el.a - back.a).abs() / el.a < 1e-9, "a");
        assert!((el.e - back.e).abs() < 1e-9, "e");
        assert!((el.i - back.i).abs() < 1e-9, "i");
        assert!(norm_deg((el.raan - back.raan).to_degrees()).abs() < 1e-7, "raan");
        assert!(norm_deg((el.argp - back.argp).to_degrees()).abs() < 1e-7, "argp");
        assert!(norm_deg((el.nu - back.nu).to_degrees()).abs() < 1e-7, "nu");
    }
}

#[test]
fn j2_causes_nodal_regression_for_prograde_orbit() {
    // A prograde (i < 90 deg) orbit should regress: RAAN decreases under J2.
    let prop = Propagator::earth();
    let (el, s0) = circular_leo(500.0, 51.6);
    let t = period(el.a, MU_EARTH);

    // Propagate several orbits to accumulate a clear secular signal.
    let orbits = 3.0;
    let steps = 6000usize;
    let dt = orbits * t / steps as f64;
    let eph = prop.propagate(&s0, dt, steps, ForceModel::J2);

    let raan0 = Elements::from_state(&eph[0].1, MU_EARTH).raan;
    let raan1 = Elements::from_state(&eph.last().unwrap().1, MU_EARTH).raan;
    let drift_deg = norm_deg((raan1 - raan0).to_degrees());

    // Expect a negative (westward) drift of order ~1 deg over three orbits.
    assert!(drift_deg < 0.0, "RAAN should regress, got {drift_deg} deg");
    assert!(drift_deg.abs() > 0.05, "regression too small: {drift_deg} deg");
}

#[test]
fn j2_and_j4_differ_from_two_body() {
    let prop = Propagator::earth();
    let (_, s0) = circular_leo(450.0, 70.0);
    let dt = 30.0;
    let steps = 200usize;
    let tb = prop.propagate(&s0, dt, steps, ForceModel::TwoBody);
    let j24 = prop.propagate(&s0, dt, steps, ForceModel::J2J4);
    let diff = (tb.last().unwrap().1.r - j24.last().unwrap().1.r).norm();
    assert!(diff > 0.0, "perturbed trajectory should differ from two-body");
}
