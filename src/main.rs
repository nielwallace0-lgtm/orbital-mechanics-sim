//! orbital-mechanics-sim — a high-precision orbit propagator and impulsive
//! manoeuvre planner.
//!
//! Run without arguments for a demonstration, or use one of the subcommands:
//!
//! ```text
//! orbital-mechanics-sim propagate [orbits] [groundtrack.csv]
//! orbital-mechanics-sim hohmann <r1_km> <r2_km>
//! orbital-mechanics-sim planechange <alt_km> <degrees>
//! ```

use std::env;
use std::fmt;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::process::ExitCode;

use orbital_mechanics_sim::elements::{period, Elements};
use orbital_mechanics_sim::groundtrack::{self, ground_track};
use orbital_mechanics_sim::maneuver::{self, hohmann, plane_change};
use orbital_mechanics_sim::propagator::{ForceModel, Propagator, State, MU_EARTH, R_EARTH};

/// Errors surfaced by the command-line interface.
#[derive(Debug)]
enum CliError {
    /// A required argument was missing.
    MissingArg(&'static str),
    /// An argument could not be parsed as a number.
    BadNumber(String),
    /// An unknown subcommand was given.
    UnknownCommand(String),
    /// An I/O error occurred (e.g. writing the CSV).
    Io(std::io::Error),
}

impl fmt::Display for CliError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CliError::MissingArg(name) => write!(f, "missing argument: <{name}>"),
            CliError::BadNumber(s) => write!(f, "could not parse number: '{s}'"),
            CliError::UnknownCommand(c) => write!(f, "unknown command: '{c}'"),
            CliError::Io(e) => write!(f, "I/O error: {e}"),
        }
    }
}

impl From<std::io::Error> for CliError {
    fn from(e: std::io::Error) -> Self {
        CliError::Io(e)
    }
}

fn parse_f64(arg: Option<&String>, name: &'static str) -> Result<f64, CliError> {
    let s = arg.ok_or(CliError::MissingArg(name))?;
    s.parse::<f64>().map_err(|_| CliError::BadNumber(s.clone()))
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().collect();
    let result = match args.get(1).map(String::as_str) {
        None => {
            run_demo();
            Ok(())
        }
        Some("propagate") => run_propagate(&args[2..]),
        Some("hohmann") => run_hohmann(&args[2..]),
        Some("planechange") => run_plane_change(&args[2..]),
        Some("help" | "-h" | "--help") => {
            print_usage();
            Ok(())
        }
        Some(other) => Err(CliError::UnknownCommand(other.to_string())),
    };

    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}\n");
            print_usage();
            ExitCode::FAILURE
        }
    }
}

fn print_usage() {
    eprintln!(
        "orbital-mechanics-sim — orbit propagator & manoeuvre planner\n\n\
         USAGE:\n  \
         orbital-mechanics-sim                         run the demo\n  \
         orbital-mechanics-sim propagate [orbits] [csv]  propagate an ISS-like LEO\n  \
         orbital-mechanics-sim hohmann <r1_km> <r2_km>   Hohmann transfer budget\n  \
         orbital-mechanics-sim planechange <alt_km> <deg> plane-change delta-v\n"
    );
}

/// Build the ISS-like reference orbit (a ~ 6778 km, e = 0.001, i = 51.6 deg).
fn iss_reference() -> (Elements, State) {
    let el = Elements {
        a: 6778.0,
        e: 0.001,
        i: 51.6_f64.to_radians(),
        raan: 0.0,
        argp: 0.0,
        nu: 0.0,
    };
    let st = el.to_state(MU_EARTH);
    (el, st)
}

fn run_demo() {
    println!("============================================================");
    println!(" orbital-mechanics-sim — demonstration");
    println!("============================================================\n");

    // 1. Orbital period of the ISS-like reference orbit.
    let (el, st0) = iss_reference();
    let t = period(el.a, MU_EARTH);
    println!("ISS-like reference orbit:");
    println!("  a = {:.3} km  e = {:.4}  i = {:.2} deg", el.a, el.e, el.i.to_degrees());
    println!("  period T = {:.1} s ({:.2} min)\n", t, t / 60.0);

    // 2. Hohmann LEO(400 km) -> GEO(35,786 km) transfer budget.
    let r1 = R_EARTH + 400.0;
    let r2 = R_EARTH + 35_786.0;
    let h = hohmann(MU_EARTH, r1, r2);
    println!("Hohmann transfer  LEO(400 km) -> GEO(35,786 km):");
    println!("  dv1 (departure)   = {:.4} km/s", h.dv1);
    println!("  dv2 (circularise) = {:.4} km/s", h.dv2);
    println!("  total dv          = {:.4} km/s", h.total);
    println!(
        "  transfer time     = {:.1} s ({:.2} h)\n",
        h.transfer_time,
        h.transfer_time / 3600.0
    );

    // 3. A few propagation steps with the J2 force model.
    let prop = Propagator::earth();
    let dt = 60.0;
    let eph = prop.propagate(&st0, dt, 5, ForceModel::J2J4);
    println!("Propagation (J2+J4, dt = {dt:.0} s):");
    println!("    t[s]        x[km]        y[km]        z[km]      speed[km/s]");
    for (time, s) in &eph {
        println!(
            "  {:6.0}  {:11.3}  {:11.3}  {:11.3}     {:8.5}",
            time,
            s.r.x,
            s.r.y,
            s.r.z,
            s.v.norm()
        );
    }
    println!();
    println!("Run `propagate`, `hohmann`, or `planechange` for more. See `help`.");
}

fn run_propagate(args: &[String]) -> Result<(), CliError> {
    let orbits = match args.first() {
        Some(s) => s.parse::<f64>().map_err(|_| CliError::BadNumber(s.clone()))?,
        None => 1.0,
    };
    let csv_path = args.get(1);

    let (el, st0) = iss_reference();
    let t_orbit = period(el.a, MU_EARTH);
    let total_time = orbits * t_orbit;

    // ~10 s sampling, rounded to a whole number of steps.
    let steps = (total_time / 10.0).ceil() as usize;
    let dt = total_time / steps as f64;

    let prop = Propagator::earth();
    let eph = prop.propagate(&st0, dt, steps, ForceModel::J2);

    println!(
        "Propagated {orbits:.2} orbit(s) = {total_time:.0} s in {steps} RK4 steps (J2 model)."
    );

    // Report the secular nodal regression by comparing osculating RAAN.
    let raan0 = Elements::from_state(&eph[0].1, MU_EARTH).raan.to_degrees();
    let raan1 = Elements::from_state(&eph.last().unwrap().1, MU_EARTH)
        .raan
        .to_degrees();
    println!(
        "  RAAN: {:.5} deg -> {:.5} deg  (drift {:.5} deg)\n",
        raan0,
        raan1,
        raan1 - raan0
    );

    let track = ground_track(&eph, 0.0);

    match csv_path {
        Some(path) => {
            write_ground_track_csv(path, &eph, &track)?;
            println!("Wrote {} ground-track samples to {path}", track.len());
        }
        None => {
            println!("Ground track (every ~1/12 orbit):");
            println!("       t[s]     lat[deg]     lon[deg]    alt[km]");
            let stride = (track.len() / 12).max(1);
            for (i, (gp, (time, _))) in track.iter().zip(eph.iter()).enumerate() {
                if i % stride == 0 {
                    println!(
                        "  {:9.0}  {:10.4}  {:11.4}  {:9.2}",
                        time, gp.lat_deg, gp.lon_deg, gp.alt_km
                    );
                }
            }
        }
    }
    Ok(())
}

fn write_ground_track_csv(
    path: &str,
    eph: &[(f64, State)],
    track: &[groundtrack::GeoPoint],
) -> Result<(), CliError> {
    let file = File::create(path)?;
    let mut w = BufWriter::new(file);
    writeln!(w, "t_s,lat_deg,lon_deg,alt_km,x_km,y_km,z_km")?;
    for ((time, s), gp) in eph.iter().zip(track.iter()) {
        writeln!(
            w,
            "{:.3},{:.6},{:.6},{:.4},{:.4},{:.4},{:.4}",
            time, gp.lat_deg, gp.lon_deg, gp.alt_km, s.r.x, s.r.y, s.r.z
        )?;
    }
    w.flush()?;
    Ok(())
}

fn run_hohmann(args: &[String]) -> Result<(), CliError> {
    let r1 = parse_f64(args.first(), "r1_km")?;
    let r2 = parse_f64(args.get(1), "r2_km")?;
    let h = hohmann(MU_EARTH, r1, r2);
    println!("Hohmann transfer  r1 = {r1:.1} km -> r2 = {r2:.1} km");
    println!("  dv1           = {:.5} km/s", h.dv1);
    println!("  dv2           = {:.5} km/s", h.dv2);
    println!("  total dv      = {:.5} km/s", h.total);
    println!(
        "  transfer time = {:.1} s ({:.3} h)",
        h.transfer_time,
        h.transfer_time / 3600.0
    );
    Ok(())
}

fn run_plane_change(args: &[String]) -> Result<(), CliError> {
    let alt = parse_f64(args.first(), "alt_km")?;
    let degrees = parse_f64(args.get(1), "degrees")?;
    let r = R_EARTH + alt;
    let dv = plane_change(MU_EARTH, r, degrees.to_radians());
    let v = maneuver::circular_speed(MU_EARTH, r);
    println!("Plane change at altitude {alt:.1} km (r = {r:.1} km):");
    println!("  circular speed = {v:.5} km/s");
    println!("  rotation       = {degrees:.3} deg");
    println!("  delta-v        = {dv:.5} km/s");
    Ok(())
}
