//! Clump motion must not depend on where the periodic faces and rank boundaries lie.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::collections::BTreeMap;
use std::process::Command;

const BOX: f64 = 0.06;
/// Bounding radius of the dimer.
const RADIUS: f64 = 0.0025;
const CASE: &str = "CLUMP_BOUNDARIES_CONFIG";
const PUSH: &str = "CLUMP_BOUNDARIES_PUSH";

/// `[tag of the first sphere, mass, position, velocity, spin]` of one body.
type State = [f64; 11];

struct Case {
    grid: [usize; 3],
    steps: usize,
    neighbor: &'static str,
    /// Boundary type on every axis.
    boundary: &'static str,
    inserts: String,
    push: Option<[f64; 2]>,
}

impl Case {
    fn config(&self) -> String {
        let [x, y, z] = self.grid;
        format!(
            r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_low = 0.0
x_high = {BOX}
y_low = 0.0
y_high = {BOX}
z_low = 0.0
z_high = {BOX}
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
skin_fraction = 1.2
bin_size = 0.005
newton = false
{neighbor}

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e6
poisson_ratio = 0.3
restitution = 0.8
friction = 0.5

[[clump.definitions]]
name = "dimer"
spheres = [{{ offset = [-0.001, 0.0, 0.0], radius = 0.0015 }}, {{ offset = [0.001, 0.0, 0.0], radius = 0.0015 }}]

{inserts}

[[run]]
name = "run"
dt = 1.0e-5
steps = {steps}
thermo = {steps}
"#,
            neighbor = self.neighbor,
            boundary = self.boundary,
            inserts = self.inserts,
            steps = self.steps,
        )
    }

    /// Runs the case in a child process and returns the final state of each body by id.
    fn run(&self) -> BTreeMap<u32, State> {
        let exe = std::env::current_exe().expect("test executable path");
        let ranks: usize = self.grid.iter().product();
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
            .env(CASE, self.config());
        if let Some([first, second]) = self.push {
            command.env(PUSH, format!("{first} {second}"));
        }
        let output = time_limit::output_without_files(&mut command);
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success(),
            "{text}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let errors = String::from_utf8_lossy(&output.stderr);
        assert!(!errors.contains("WARNING: Body"), "lost spheres: {errors}");
        let mut bodies = BTreeMap::new();
        for (_, row) in text.lines().filter_map(|line| line.split_once("BODY ")) {
            let mut row = row.split(' ');
            let id = row.next().unwrap().parse().unwrap();
            let state: Vec<f64> = row.map(|x| x.parse().unwrap()).collect();
            let previous = bodies.insert(id, state.try_into().unwrap());
            assert!(previous.is_none(), "body {id} is on two ranks");
        }
        bodies
    }
}

/// Sets the x-velocity of bodies 1 and 2 before the run.
fn push(mut bodies: ResMut<MultisphereBodyStore>) {
    let Ok(speeds) = std::env::var(PUSH) else {
        return;
    };
    let speeds: Vec<f64> = speeds.split(' ').map(|x| x.parse().unwrap()).collect();
    for body in &mut bodies.bodies {
        if let Some(&speed) = speeds.get(body.id as usize - 1) {
            body.com_vel[0] = speed;
        }
    }
}

fn report(bodies: Res<MultisphereBodyStore>, run: Res<RunConfig>, mut step: Local<u32>) {
    *step += 1;
    if *step != run.current_stage(0).steps {
        return;
    }
    for b in &bodies.bodies {
        let state: Vec<String> = [b.sub_sphere_tags[0] as f64, b.total_mass]
            .iter()
            .chain(&b.com_pos)
            .chain(&b.com_vel)
            .chain(&b.omega)
            .map(|x| format!("{x:e}"))
            .collect();
        println!("\nBODY {} {}", b.id, state.join(" "));
    }
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(config) = std::env::var(CASE) else {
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
        .add_plugins(ClumpPlugin);
    app.add_setup_system(push, ScheduleSetupSet::PostSetup);
    app.add_update_system(report, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();
}

/// Largest difference in velocity between two states, in m/s; spin counts as surface speed.
fn motion_difference(a: &State, b: &State) -> f64 {
    let difference = |i: usize| (a[i] - b[i]).abs() * if i < 8 { 1.0 } else { RADIUS };
    (5..11).map(difference).fold(0.0, f64::max)
}

/// Allowed difference in m/s; a contact force carries the rounding of the stored positions.
fn tolerance() -> f64 {
    f64::max(1.0e-9, 1.0e3 * Real::EPSILON as f64)
}

/// Two dimers that drift and collide near `x`, with a resting dimer in each quarter of the box.
///
/// SOIL rebuilds the neighbor list on every step while a rank is empty, which hides stale lists.
fn collision(ranks: usize, x: f64, drift: f64) -> BTreeMap<u32, State> {
    let pair = [[x - 0.0029, 0.031, 0.031], [x + 0.0029, 0.0315, 0.0312]];
    let resting = [0.5, 1.5, 2.5, 3.5].map(|quarter| [quarter * BOX / 4.0, 0.01, 0.01]);
    let inserts = pair.iter().chain(&resting).map(|p| {
        let low = p.map(|c| c.rem_euclid(BOX));
        let high = low.map(|c| c + 1.0e-15);
        format!(
            r#"
[[clump.insert]]
definition = "dimer"
count = 1
density = 2500.0
material = "glass"
region = {{ type = "block", min = {low:?}, max = {high:?} }}
"#
        )
    });
    let case = Case {
        grid: [ranks, 1, 1],
        steps: 600,
        neighbor: "",
        boundary: "periodic",
        inserts: inserts.collect(),
        push: Some([drift + 0.2, drift - 0.2]),
    };
    case.run()
}

fn assert_collisions_match_mid_box(ranks: usize) {
    // In these cases a body crosses the face between a list build and the first contact.
    for (x, drift) in [(0.001603, 0.4), (0.001903, 0.3), (-0.001597, -0.4)] {
        let expected = collision(1, 0.5 * BOX + x, drift);
        assert!(expected[&1][5] < drift + 0.1, "the dimers must collide");
        let bodies = collision(ranks, x, drift);
        assert_eq!(bodies.len(), expected.len());
        for (id, body) in &bodies {
            let error = motion_difference(body, &expected[id]);
            assert!(
                error < tolerance(),
                "body {id}, {ranks} ranks, x = {x}: off by {error:e}"
            );
        }
    }
}

#[test]
fn a_collision_across_a_periodic_face_matches_one_in_mid_box() {
    assert_collisions_match_mid_box(1);
}

#[cfg(feature = "mpi_backend")]
#[test]
fn a_collision_across_a_periodic_rank_boundary_matches_one_in_mid_box() {
    assert_collisions_match_mid_box(2);
}

/// Fifty dimers that start in a corner of the box, moving at up to 0.8 m/s per axis.
///
/// The dimers cross the skin faster than the list is sorted, so rebuilds caused by motion fall
/// between the sorts. Both wrap and migrate the bodies.
#[cfg(feature = "mpi_backend")]
fn gas(grid: [usize; 3], seed: u64) -> BTreeMap<u32, State> {
    let case = Case {
        grid,
        steps: 4000,
        neighbor: "sort_every = 100",
        boundary: "periodic",
        inserts: format!(
            r#"
[[clump.insert]]
definition = "dimer"
count = 50
density = 2500.0
material = "glass"
velocity = 0.8
random_orientation = true
seed = {seed}
region = {{ type = "block", min = [0.004, 0.004, 0.004], max = [0.027, 0.027, 0.056] }}
"#
        ),
        push: None,
    };
    case.run()
}

#[cfg(feature = "mpi_backend")]
#[test]
fn a_gas_that_is_sorted_between_rebuilds_matches_serial() {
    for seed in [1, 3] {
        let expected = gas([1, 1, 1], seed);
        let bodies = gas([2, 2, 2], seed);
        assert_eq!(bodies.len(), 50);
        for (id, body) in &bodies {
            let error = motion_difference(body, &expected[id]);
            assert!(
                error < tolerance(),
                "body {id}, seed {seed}: off by {error:e}"
            );
        }
    }
}

/// Two blocks of clumps placed at random between spheres, after one step.
#[cfg(feature = "mpi_backend")]
fn start(grid: [usize; 3], seed: u64) -> BTreeMap<u32, State> {
    let block = r#"
[[clump.insert]]
definition = "dimer"
count = 3
density = 2500.0
material = "glass"
velocity = 0.4
random_orientation = true
"#;
    let case = Case {
        grid,
        steps: 1,
        neighbor: "",
        boundary: "periodic",
        inserts: format!(
            r#"
{block}seed = {seed}
{block}seed = {other}

[[particles.insert]]
material = "glass"
count = 150
radius = 0.003
density = 2500.0
seed = {seed}
"#,
            other = seed + 100,
        ),
        push: None,
    };
    case.run()
}

#[cfg(feature = "mpi_backend")]
#[test]
fn inserted_clumps_do_not_depend_on_the_rank_layout() {
    for seed in 0..4 {
        let expected = start([1, 1, 1], seed);
        assert_eq!(expected.len(), 6);
        for grid in [[4, 1, 1], [1, 3, 2]] {
            assert_eq!(start(grid, seed), expected, "seed {seed} on {grid:?}");
        }
    }
}

/// Eighty dimers that fly apart in a box with fixed faces, through which many of them leave.
fn escape(grid: [usize; 3], seed: u64) -> BTreeMap<u32, State> {
    let case = Case {
        grid,
        steps: 4000,
        neighbor: "",
        boundary: "fixed",
        inserts: format!(
            r#"
[[clump.insert]]
definition = "dimer"
count = 80
density = 2500.0
material = "glass"
velocity = 1.0
random_orientation = true
seed = {seed}
"#
        ),
        push: None,
    };
    case.run()
}

#[test]
fn a_clump_leaves_a_fixed_box_as_a_whole_on_any_rank_layout() {
    let grids: &[[usize; 3]] = if cfg!(feature = "mpi_backend") {
        &[[2, 1, 1], [4, 1, 1], [2, 2, 1]]
    } else {
        &[]
    };
    for seed in [1, 2, 3] {
        let expected = escape([1, 1, 1], seed);
        assert!((5..60).contains(&expected.len()), "{}", expected.len());
        for (id, body) in &expected {
            let inside = body[2..5].iter().all(|x| (-0.001..BOX + 0.001).contains(x));
            assert!(
                inside,
                "body {id} is still tracked outside the box: {body:?}"
            );
        }
        for &grid in grids {
            let bodies = escape(grid, seed);
            let ids = |bodies: &BTreeMap<u32, State>| bodies.keys().copied().collect::<Vec<_>>();
            assert_eq!(ids(&bodies), ids(&expected), "seed {seed} on {grid:?}");
            for (id, body) in &bodies {
                let error = motion_difference(body, &expected[id]);
                assert!(
                    error < tolerance(),
                    "body {id}, seed {seed} on {grid:?}: off by {error:e}"
                );
            }
        }
    }
}
