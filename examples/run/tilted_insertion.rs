//! What happens to a particle that is inserted inside a tilted box but beyond its cell, where the
//! box has a fixed face: the next rebuild removes it, before it touches anything, and counts it.
//!
//! `[deform]` tilts only boxes that are periodic along x and y, so the test sets the tilt itself.
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_atom::nearest_in_cell;
use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::collections::BTreeMap;
use std::io::Write;
use std::process::Command;

const CASE: &str = "TILTED_INSERTION_CONFIG";
const TILT: &str = "TILTED_INSERTION_TILT";
const OUTPUT: &str = "TILTED_INSERTION_OUTPUT";
const STEPS: usize = 40;
const RADIUS: f64 = 0.02;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [1, 2, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// How the particle beyond the cell is inserted.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stray {
    None,
    AtStart,
    /// By rate insertion in step 10.
    ByRate,
}

#[derive(Debug)]
struct Outcome {
    /// Position by tag after the setup (0) and after every step.
    steps: Vec<BTreeMap<u32, [f64; 3]>>,
    /// Particles counted as removed at fixed faces, after every step.
    removed: Vec<u64>,
    text: String,
}

/// Fixed along x; `tilt` is the tilt of y along x, and mirrors the setup if it is negative.
fn run(stray: Stray, tilt: f64, [x, y, z]: [usize; 3]) -> Outcome {
    let dir = time_limit::new_dir("tilted_insertion");
    let mirror = |x: f64| if tilt < 0.0 { 1.0 - x } else { x };
    // Fractions of the cell. Some of these particles cross borders of ranks and the face in y.
    let mut places = Vec::new();
    for a in [0.12, 0.49, 0.55] {
        for b in [0.1, 0.49, 0.98] {
            places.extend([0.25, 0.75].map(|z| [a + tilt.abs() * b, b, z]));
        }
    }
    // At this height the cell begins at 0.36. This particle overlaps the one beyond it at the start.
    let beyond = [0.34, 0.8, 0.5];
    places.push([beyond[0] + 1.9 * RADIUS, beyond[1], beyond[2]]);
    if stray == Stray::AtStart {
        places.push(beyond);
    }
    let rows: String = places
        .iter()
        .map(|[x, y, z]| format!("{:?},{y:?},{z:?}\n", mirror(*x)))
        .collect();
    std::fs::write(dir.join("p.csv"), format!("x,y,z\n{rows}")).unwrap();
    let common = format!(
        "material = \"glass\"\nradius = {RADIUS}\ndensity = 2500.0\n\
         velocity_x = {:?}\nvelocity_y = 8.0\n",
        8.0 * tilt.signum()
    );
    let rate = if stray == Stray::ByRate {
        let ends = [beyond[0] - 1.0e-6, beyond[0] + 1.0e-6].map(mirror);
        let [y, z] = [beyond[1], beyond[2]];
        format!(
            "[[particles.insert]]\n{common}rate = 1\nrate_start = 10\nrate_limit = 1\n\
             region = {{ type = \"block\", min = [{:?}, {y:?}, {z:?}], max = [{:?}, {:?}, {:?}] }}\n",
            ends[0].min(ends[1]),
            ends[0].max(ends[1]),
            y + 1.0e-6,
            z + 1.0e-6
        )
    } else {
        String::new()
    };
    let config = format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
boundary_x = "fixed"

[neighbor]
bin_size = 0.1

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
friction = 0.5

[[particles.insert]]
source = "file"
format = "csv"
file = "{}"
columns = {{ x = 0, y = 1, z = 2 }}
{common}
{rate}
[run]
dt = 1.0e-4
steps = {STEPS}
thermo = 20
"#,
        dir.join("p.csv").display()
    );
    let ranks = x * y * z;
    let exe = std::env::current_exe().expect("test executable path");
    let mut command = Command::new(if ranks == 1 {
        exe.as_os_str()
    } else {
        "mpirun".as_ref()
    });
    if ranks > 1 {
        command.args(["--oversubscribe", "-n", &ranks.to_string()]);
        command.arg(&exe);
    }
    let command = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(TILT, format!("{tilt:?}"))
        .env(OUTPUT, &dir);
    let output = time_limit::output(command, &dir);
    let text = time_limit::text(&output);
    let case = format!("{stray:?} {tilt} {ranks} ranks");
    assert!(output.status.success(), "{case}: {text}");

    let mut steps = vec![BTreeMap::new(); STEPS + 1];
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap();
        for line in text.lines() {
            let row: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
            let previous = steps[row[0] as usize].insert(row[1] as u32, [row[2], row[3], row[4]]);
            assert!(previous.is_none(), "{case}: two particles for {line}");
        }
    }
    let removed = std::fs::read_to_string(dir.join("removed")).unwrap();
    let removed = removed.lines().map(|n| n.parse().unwrap()).collect();
    std::fs::remove_dir_all(dir).unwrap();
    Outcome {
        steps,
        removed,
        text,
    }
}

fn append(name: &str, text: &str) {
    let path = format!("{}/{name}", std::env::var(OUTPUT).unwrap());
    let file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path);
    file.unwrap().write_all(text.as_bytes()).unwrap();
}

fn write_particles(atoms: &Atom, comm: &CommResource, step: usize) {
    let rows: String = (0..atoms.nlocal() as usize)
        .map(|i| {
            let [x, y, z] = atoms.pos[i];
            format!("{step} {} {x:e} {y:e} {z:e}\n", atoms.tag[i])
        })
        .collect();
    append(&comm.rank().to_string(), &rows);
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(config) = std::env::var(CASE) else {
        return;
    };
    let tilt: f64 = std::env::var(TILT).unwrap().parse().unwrap();
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: std::env::var(OUTPUT).ok(),
    });
    app.add_plugins(CorePlugins);
    // Registered before the insertion, since setup systems run in the order of registration.
    app.add_setup_system(
        (move |mut domain: ResMut<Domain>| {
            domain.triclinic = true;
            domain.tilt = [tilt, 0.0, 0.0];
        })
        .after(domain_read_input),
        ScheduleSetupSet::Setup,
    );
    app.add_plugins(GranularDefaultPlugins);
    app.add_setup_system(
        |atoms: Res<Atom>, domain: Res<Domain>, comm: Res<CommResource>| {
            for &pos in &atoms.pos[..atoms.nlocal() as usize] {
                // In a box that is still straight, other ranks would have stored some particles.
                let place = nearest_in_cell(&domain, pos.map(f64::from));
                assert!(domain.owns(place), "{pos:?} was not inserted by its owner");
            }
            write_particles(&atoms, &comm, 0);
        },
        ScheduleSetupSet::PostSetup,
    );
    app.add_update_system(
        |atoms: Res<Atom>, comm: Res<CommResource>, mut step: Local<usize>| {
            *step += 1;
            write_particles(&atoms, &comm, *step);
            let removed = comm.all_reduce_sum_f64(atoms.removed_at_fixed_faces() as f64);
            if comm.rank() == 0 {
                append("removed", &format!("{removed}\n"));
            }
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

const MESSAGE: &str = "1 atom left the box through a fixed face";

#[test]
fn a_particle_beyond_the_cell_is_removed_once_and_counted() {
    for tilt in [0.45, -0.45] {
        for &grid in LAYOUTS {
            let expected = run(Stray::None, tilt, grid);
            let tag = expected.steps[0].len() as u32;
            assert_eq!(tag, 19, "{tilt} {grid:?}: all others are in the cell");
            assert_eq!(expected.removed, [0; STEPS], "{tilt} {grid:?}");
            for stray in [Stray::AtStart, Stray::ByRate] {
                let case = format!("{stray:?} {tilt} {grid:?}");
                let mut outcome = run(stray, tilt, grid);
                // Without it, the particle was never there.
                let at_start = outcome.steps[0].remove(&tag);
                assert_eq!(at_start.is_some(), stray == Stray::AtStart, "{case}");
                // The first step that could see it: from then on it is gone, and counted once.
                let gone = if stray == Stray::AtStart { 1 } else { 11 };
                let removed: Vec<u64> = (1..=STEPS).map(|k| u64::from(k >= gone)).collect();
                assert_eq!(outcome.removed, removed, "{case}");
                assert_eq!(
                    outcome.text.matches(MESSAGE).count(),
                    1,
                    "{case}: {}",
                    outcome.text
                );
                // No other particle moves differently, also not the one it overlapped.
                assert_eq!(outcome.steps, expected.steps, "{case}");
            }
        }
    }
}
