//! A clump that is not together on one rank must stop the run on every rank, and only then.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::process::{Command, Output};
use std::time::{Duration, Instant};

const CASE: &str = "CLUMP_GUARD_CASE";
const CONFIG: &str = "CLUMP_GUARD_CONFIG";

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Step in which a case breaks clump 1.
const BREAK: usize = 7;

/// Breaks clump 1 on the rank that holds it.
fn break_clump(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut bodies: ResMut<MultisphereBodyStore>,
    run_state: Res<RunState>,
    mut done: Local<bool>,
) {
    if *done || run_state.total_cycle < BREAK {
        return;
    }
    *done = true;
    match std::env::var(CASE).as_deref() {
        Ok("body") => {
            bodies.bodies.retain(|body| body.id != 1);
            bodies.generate_map();
        }
        Ok("sphere") => {
            let sphere = bodies
                .bodies
                .iter()
                .find(|body| body.id == 1)
                .map(|body| body.sub_sphere_tags[0]);
            let nlocal = atoms.nlocal() as usize;
            let found = (0..nlocal).find(|&i| Some(atoms.tag[i]) == sphere);
            if let Some(i) = found {
                let mut store = ParticleStore::new(&mut atoms, &registry);
                store.discard_ghosts().unwrap();
                store.swap_remove(i).unwrap();
            }
        }
        _ => {}
    }
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(config) = std::env::var(CONFIG) else {
        return;
    };
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(FixesPlugin)
        .add_plugins(SoilFixesPlugin)
        .add_plugins(ClumpPlugin);
    app.add_update_system(break_clump, ParticleSimScheduleSet::Setup);
    app.add_update_system(
        |bodies: Res<MultisphereBodyStore>,
         atoms: Res<Atom>,
         comm: Res<CommResource>,
         run_state: Res<RunState>| {
            if run_state.total_cycle == 599 {
                let bodies = comm.all_reduce_sum_f64(bodies.bodies.len() as f64);
                let spheres = comm.all_reduce_sum_f64(f64::from(atoms.nlocal()));
                if comm.rank() == 0 {
                    println!("END {bodies} {spheres}");
                }
            }
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// 30 clumps and `more` in a box of size 1, in two stages of 300 steps.
fn run(case: &str, boundary: &str, more: &str, later: &str, [x, y, z]: [usize; 3]) -> Output {
    let clumps = if case == "none" {
        ""
    } else {
        r#"
[[clump.insert]]
definition = "pair"
count = 30
density = 2500.0
material = "glass"
velocity = 2.0
random_orientation = true
"#
    };
    let config = format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
bin_size = 0.06

[gravity]
gz = -10.0

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
friction = 0.3

[[clump.definitions]]
name = "pair"
spheres = [{{ offset = [-0.02, 0.0, 0.0], radius = 0.02 }}, {{ offset = [0.02, 0.0, 0.0], radius = 0.02 }}]
{clumps}{more}
[[run]]
dt = 5.0e-4
steps = 300
thermo = 1000

[[run]]
dt = 5.0e-4
steps = 300
thermo = 1000
{later}"#
    );
    let exe = std::env::current_exe().expect("test executable path");
    let ranks = x * y * z;
    let mut command = if ranks == 1 {
        Command::new(exe)
    } else {
        let mut mpi = Command::new("mpirun");
        mpi.args(["--oversubscribe", "-n", &ranks.to_string()])
            .arg(exe);
        mpi
    };
    command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, case)
        .env(CONFIG, config);
    time_limit::output_without_files(&mut command)
}

fn stops(case: &str, message: &str) {
    for &grid in LAYOUTS {
        let start = Instant::now();
        let output = run(case, "periodic", "", "", grid);
        let text = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "{case} {grid:?} goes on");
        assert!(text.contains(message), "{case} {grid:?}: {text}");
        assert!(text.contains(&format!("in step {BREAK}")), "{text}");
        assert!(start.elapsed() < Duration::from_secs(60), "{grid:?}");
    }
}

#[test]
fn a_sphere_without_its_body_stops_the_run() {
    stops("body", "of clump 1 is without its body on rank ");
}

#[test]
fn a_body_without_all_its_spheres_stops_the_run() {
    stops("sphere", "clump 1 has only 1 of its 2 spheres on rank ");
}

/// Bodies and spheres at the end of a run that must not stop.
fn goes_on(case: &str, boundary: &str, more: &str, later: &str, grid: [usize; 3]) -> [usize; 2] {
    let output = run(case, boundary, more, later, grid);
    let text = String::from_utf8_lossy(&output.stdout);
    let errors = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{grid:?} {more}: {errors}");
    let (_, end) = text.split_once("END ").expect("the result of rank 0");
    let mut end = end.split_whitespace().map(|n| n.parse().unwrap());
    [end.next().unwrap(), end.next().unwrap()]
}

#[test]
fn held_leaving_and_later_particles_do_not_stop_the_run() {
    let hold = |fix: &str, name: &str, max: f64| {
        format!(
            "\n[[group]]\nname = \"{name}\"\ndynamic = false\nregion = {{ type = \"block\", \
             min = [-1.0, -1.0, -1.0], max = [{max:?}, 2.0, 2.0] }}\n\n[[{fix}]]\ngroup = \"{name}\"\n"
        )
    };
    let later = r#"
[[run.particles.insert]]
material = "glass"
count = 20
radius = 0.01
density = 2500.0
region = { type = "block", min = [0.1, 0.1, 0.1], max = [0.9, 0.9, 0.9] }
"#;
    for &grid in LAYOUTS {
        for more in ["", &hold("freeze", "f", 0.5), &hold("pin", "p", 0.5)] {
            assert_eq!(goes_on("", "periodic", more, "", grid), [30, 60], "{more}");
        }
        assert_eq!(goes_on("", "periodic", "", later, grid), [30, 80]);
        assert_eq!(goes_on("none", "periodic", "", later, grid), [0, 20]);
        // Some clumps have left through the open faces, each as a whole.
        let [bodies, spheres] = goes_on("", "fixed", "", "", grid);
        assert!(bodies < 30 && spheres == 2 * bodies, "{bodies} {spheres}");
    }
}
