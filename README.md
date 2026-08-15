# orbital-mechanics-sim

A high-precision Earth-orbit propagator and impulsive manoeuvre planner written
in idiomatic Rust. It integrates the Earth-centred inertial (ECI) equations of
motion with a classical RK4 scheme, models the dominant zonal-harmonic
perturbations `J2` and `J4`, converts between Cartesian state vectors and
classical orbital elements, plans Hohmann and plane-change manoeuvres, and
produces geodetic ground tracks on the WGS84 ellipsoid.

All quantities use **kilometres**, **kilometres per second**, **seconds**, and
**radians** internally (the CLI accepts and prints degrees where natural).

## Physics and force models

| Effect | Model | Reference |
| --- | --- | --- |
| Central gravity | `a = -mu r / |r|^3` | Two-body / Keplerian |
| Earth oblateness | `J2` zonal harmonic, ECI closed form | Vallado, *Fundamentals of Astrodynamics* |
| Higher-order zonal | `J4` zonal harmonic, ECI closed form | Curtis, *Orbital Mechanics for Engineering Students* |
| Integration | Fixed-step Runge–Kutta 4 over `[r, v]` | — |

Constants (Earth):

```
mu  = 398600.4418 km^3/s^2     R_e = 6378.137 km
J2  = 1.08262668e-3            J4  = -1.61996e-6
```

The `J2` acceleration uses `k = -3/2 J2 mu R_e^2 / r^5`:

```
a_x = k x (1 - 5 z^2/r^2)
a_y = k y (1 - 5 z^2/r^2)
a_z = k z (3 - 5 z^2/r^2)
```

The `J4` acceleration is derived from the gradient of the fourth-degree zonal
geopotential term with `c = (15/8) J4 mu R_e^4 / r^7`:

```
a_x = c x (1 - 14 (z/r)^2 + 21 (z/r)^4)
a_y = c y (1 - 14 (z/r)^2 + 21 (z/r)^4)
a_z = c z (5 - (70/3)(z/r)^2 + 21 (z/r)^4)
```

The force model is selectable per call via `ForceModel::{TwoBody, J2, J2J4}`.

## Modules

- `propagator` — `State`, `Propagator`, `ForceModel`, RK4 `step`/`propagate`.
- `elements` — `Elements`, `elements_to_state` / `state_to_elements`, `period`.
- `maneuver` — `hohmann`, `plane_change`, `hohmann_with_plane_change`.
- `groundtrack` — ECI→ECEF (GMST rotation) → geodetic lat/lon/alt, `ground_track`.

## Build, run, and test

```sh
cargo run                       # run the built-in demo
cargo run -- help               # show CLI usage
cargo test                      # unit + integration tests
```

## CLI usage

```sh
# Propagate the ISS-like reference orbit for N orbits; optionally write a CSV.
cargo run -- propagate 1
cargo run -- propagate 2 groundtrack.csv

# Hohmann transfer budget between two circular radii (km, measured from centre).
cargo run -- hohmann 6778 42164

# Plane-change delta-v at a given altitude (km) and rotation (deg).
cargo run -- planechange 500 28.5
```

The `propagate` subcommand reports the secular nodal regression (RAAN drift)
caused by `J2` and either prints a sampled ground track or, if a path is given,
writes a full `t, lat, lon, alt, x, y, z` CSV.

## Sample expected output

`cargo run` (default demo), abbreviated:

```
ISS-like reference orbit:
  a = 6778.000 km  e = 0.0010  i = 51.60 deg
  period T = 5552.8 s (92.55 min)

Hohmann transfer  LEO(400 km) -> GEO(35,786 km):
  dv1 (departure)   = 2.4424 km/s
  dv2 (circularise) = 1.4661 km/s
  total dv          = 3.9085 km/s
  transfer time     = 19035.5 s (5.29 h)
```

`cargo run -- hohmann 6778 42164`:

```
Hohmann transfer  r1 = 6778.0 km -> r2 = 42164.0 km
  dv1           = 2.42570 km/s
  dv2           = 1.46479 km/s
  total dv      = 3.89049 km/s
  transfer time = 19035.5 s (5.288 h)
```

(Exact figures depend on the radii supplied; the LEO→GEO total is ≈3.9 km/s.)

## Verification

The test suite asserts the properties that matter for a propagator:

- **Energy conservation** — two-body specific energy stays constant to <1e-6
  relative over a full orbit of RK4.
- **Period closure** — a circular orbit returns to its initial state after one
  computed period.
- **Manoeuvre budgets** — Hohmann LEO→GEO totals ≈3.9 km/s; plane-change matches
  the `2 v sin(Δθ/2)` closed form.
- **Element round-trips** — `elements → state → elements` reproduces the inputs.
- **`J2` nodal regression** — a prograde orbit's RAAN drifts westward, as
  predicted by `dΩ/dt = -3/2 n J2 (R_e/p)^2 cos i`.

## License

MIT.
