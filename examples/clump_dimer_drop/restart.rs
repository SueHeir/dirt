//! A run of clumps that is resumed from a checkpoint must match the uninterrupted run.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_granular::tangential::ContactHistoryStore;
use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::{Command, Output};

const CASE: &str = "CLUMP_RESTART_CONFIG";
const OUTPUT: &str = "CLUMP_RESTART_OUTPUT";
const PRINT_LAST: &str = "CLUMP_RESTART_PRINT_LAST";
/// Bounding radius of the trimer.
const RADIUS: f64 = 0.0027;
/// Steps before and after the checkpoint.
const HALF: usize = 5000;

/// Position, velocity, orientation and angular momentum over the largest moment of inertia.
type Body = [f64; 13];

#[derive(Debug, Default)]
struct State {
    bodies: BTreeMap<u32, Body>,
    /// Tangential spring length of each contact, by the tags of the pair.
    contacts: BTreeMap<(u32, u32), f64>,
    /// Tangential spring length of each wall contact, by tag and wall.
    walls: BTreeMap<(u32, u32), f64>,
}

/// How the first run writes its last checkpoint.
#[derive(Clone, Copy, PartialEq)]
enum Checkpoint {
    Interval,
    StageOverride,
    StageEnd,
}

struct Case {
    grid: [usize; 3],
    format: &'static str,
    checkpoint: Checkpoint,
    print_last: bool,
    dir: PathBuf,
}

const INSERT: &str = r#"
[[clump.insert]]
definition = "trimer"
count = 40
density = 2500.0
material = "glass"
velocity = 0.3
random_orientation = true
seed = 5

[[clump.insert]]
definition = "dimer"
count = 40
density = 2500.0
material = "glass"
velocity = 0.3
random_orientation = true
seed = 6
"#;

impl Case {
    fn new(name: &str, grid: [usize; 3]) -> Self {
        let dir = std::env::temp_dir().join(format!("clump_restart_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Case {
            grid,
            format: "bincode",
            checkpoint: Checkpoint::Interval,
            print_last: false,
            dir,
        }
    }

    fn config(&self, insert: &str, restart: &str, run: &str) -> String {
        let [x, y, z] = self.grid;
        format!(
            r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_low = 0.0
x_high = 0.02
y_low = 0.0
y_high = 0.02
z_low = 0.0
z_high = 0.05
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = 0.004

[gravity]
gz = -60.0

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "glass"

[[wall]]
point_z = 0.05
normal_z = -1.0
material = "glass"

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e6
poisson_ratio = 0.3
restitution = 0.5
friction = 0.5

[[clump.definitions]]
name = "dimer"
spheres = [{{ offset = [-0.001, 0.0, 0.0], radius = 0.0015 }}, {{ offset = [0.001, 0.0, 0.0], radius = 0.0015 }}]

[[clump.definitions]]
name = "trimer"
spheres = [{{ offset = [-0.0012, -0.0004, 0.0], radius = 0.0014 }}, {{ offset = [0.0012, -0.0004, 0.0], radius = 0.0014 }}, {{ offset = [0.0, 0.0008, 0.0], radius = 0.0014 }}]
{insert}
[restart]
format = "{format}"
{restart}

[[run]]
dt = 1.0e-5
{run}
"#,
            format = self.format,
        )
    }

    fn start(&self, config: &str) -> Output {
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
            .env(CASE, config)
            .env(OUTPUT, &self.dir)
            .envs(self.print_last.then_some((PRINT_LAST, "1")));
        command.output().expect("start the child simulation")
    }

    fn state(&self, config: &str) -> State {
        let output = self.start(config);
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let ranks: usize = self.grid.iter().product();
        let text: String = (0..ranks)
            .map(|rank| std::fs::read_to_string(self.dir.join(format!("state_{rank}"))).unwrap())
            .collect();
        let mut state = State::default();
        for line in text.lines() {
            let row: Vec<&str> = line.split(' ').collect();
            let id = |i: usize| row[i].parse::<u32>().unwrap();
            let values = |i: usize| row[i..].iter().map(|x| x.parse::<f64>().unwrap());
            let previous = match row[0] {
                "body" => {
                    let body = values(2).collect::<Vec<_>>().try_into().unwrap();
                    state.bodies.insert(id(1), body).is_some()
                }
                "contact" => {
                    let pair = (id(1).min(id(2)), id(1).max(id(2)));
                    let spring = values(3).next().unwrap();
                    state.contacts.insert(pair, spring).is_some()
                }
                _ => {
                    let spring = values(3).next().unwrap();
                    state.walls.insert((id(1), id(2)), spring).is_some()
                }
            };
            assert!(!previous, "{} is reported twice", row[..3].join(" "));
        }
        state
    }

    fn uninterrupted(&self) -> State {
        self.state(&self.config(INSERT, "", &format!("steps = {}", 2 * HALF)))
    }

    /// Writes the checkpoint after [`HALF`] steps; later steps must not write another one.
    fn write_checkpoint(&self) -> State {
        let step = HALF - 1;
        let (restart, run) = match self.checkpoint {
            Checkpoint::Interval => (format!("interval = {step}"), ""),
            Checkpoint::StageOverride => ("".into(), "restart_interval = 4999"),
            Checkpoint::StageEnd => ("".into(), "save_at_end = true"),
        };
        self.state(&self.config(INSERT, &restart, &format!("steps = {HALF}\n{run}")))
    }

    fn resumed(&self, insert: &str) -> State {
        self.state(&self.config(insert, "read = true", &format!("steps = {HALF}")))
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn write_state(
    atoms: Res<Atom>,
    bodies: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, (Read<ContactHistoryStore>, Read<WallSpringStore>)>,
    run: Res<RunConfig>,
    comm: Res<CommResource>,
    mut step: Local<u32>,
) {
    *step += 1;
    if *step != run.current_stage(0).steps {
        return;
    }
    let mut rows = Vec::new();
    let length = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    for b in &bodies.bodies {
        let inertia = b.principal_moments.into_iter().fold(0.0, f64::max);
        let state: Vec<String> = b
            .com_pos
            .iter()
            .chain(&b.com_vel)
            .chain(&b.quaternion)
            .copied()
            .chain(b.angmom.map(|l| l / inertia))
            .map(|x| format!("{x:e}"))
            .collect();
        rows.push(format!("body {} {}", b.id, state.join(" ")));
    }
    particles.with(|(contacts, walls)| {
        for i in 0..atoms.nlocal() as usize {
            for (partner, history, _) in &contacts.contacts[i] {
                let spring = length([history[0], history[1], history[2]]);
                rows.push(format!("contact {} {partner} {spring:e}", atoms.tag[i]));
            }
            for spring in walls.rows.get(i).into_iter().flatten() {
                let length = length(spring.tangential);
                rows.push(format!("wall {} {} {length:e}", atoms.tag[i], spring.index));
            }
        }
    });
    let dir = std::env::var(OUTPUT).unwrap();
    std::fs::write(
        format!("{dir}/state_{}", comm.rank()),
        rows.join("\n") + "\n",
    )
    .unwrap();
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
        output_dir: std::env::var(OUTPUT).ok(),
    });
    // `PrintPlugin` loads checkpoints.
    let print_last = std::env::var(PRINT_LAST).is_ok();
    if print_last {
        app.add_plugins(CommunicationPlugin)
            .add_plugins(DomainPlugin)
            .add_plugins(NeighborPlugin)
            .add_plugins(GroupPlugin)
            .add_plugins(RunPlugin);
    } else {
        app.add_plugins(CorePlugins);
    }
    app.add_plugins(GranularDefaultPlugins)
        .add_plugins(WallPlugin)
        .add_plugins(GravityPlugin)
        .add_plugins(ClumpPlugin);
    if print_last {
        app.add_plugins(PrintPlugin);
    }
    app.add_update_system(
        write_state.after(dirt_core::dirt_clump::update_clump_positions),
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// Largest difference in position (in radii), velocity (m/s) and orientation; spin is surface speed.
fn difference(a: &Body, b: &Body) -> [f64; 3] {
    let part = |range: std::ops::Range<usize>, scale: f64| {
        range
            .map(|i| (a[i] - b[i]).abs() * scale)
            .fold(0.0, f64::max)
    };
    [
        part(0..3, 1.0 / RADIUS),
        part(3..6, 1.0).max(part(10..13, RADIUS)),
        part(6..10, 1.0),
    ]
}

fn assert_same(resumed: &State, expected: &State, what: &str) {
    assert_eq!(expected.bodies.len(), 80, "{what}");
    assert!(
        expected.contacts.len() > 40,
        "{what}: {} contacts",
        expected.contacts.len()
    );
    assert!(
        expected.walls.len() > 10,
        "{what}: {} wall contacts",
        expected.walls.len()
    );
    assert_eq!(resumed.bodies.len(), 80, "{what}");
    let mut worst = [0.0_f64; 5];
    for (id, body) in &expected.bodies {
        let difference = difference(&resumed.bodies[id], body);
        (0..3).for_each(|k| worst[k] = worst[k].max(difference[k]));
    }
    for (slot, (a, b)) in [
        (&resumed.contacts, &expected.contacts),
        (&resumed.walls, &expected.walls),
    ]
    .into_iter()
    .enumerate()
    {
        for key in a.keys().chain(b.keys()) {
            let spring = |x: &BTreeMap<_, f64>| x.get(key).copied().unwrap_or(0.0);
            worst[3 + slot] = worst[3 + slot].max((spring(a) - spring(b)).abs() / RADIUS);
        }
    }
    println!("{what}: position, velocity, orientation, contacts, walls off by {worst:?}");
    let tolerance = f64::max(1.0e-8, 1.0e4 * Real::EPSILON as f64);
    assert!(worst.iter().all(|&x| x < tolerance), "{what}: {worst:?}");
}

fn assert_resumed_run_matches(name: &str, grid: [usize; 3]) {
    let case = Case::new(name, grid);
    let expected = case.uninterrupted();
    case.write_checkpoint();
    assert_same(&case.resumed(INSERT), &expected, name);
}

#[test]
fn a_resumed_run_matches_an_uninterrupted_run() {
    assert_resumed_run_matches("serial", [1, 1, 1]);
}

#[cfg(feature = "mpi_backend")]
#[test]
fn a_resumed_run_matches_an_uninterrupted_run_on_two_ranks() {
    assert_resumed_run_matches("two_ranks", [2, 1, 1]);
}

#[cfg(feature = "mpi_backend")]
#[test]
fn a_resumed_run_matches_an_uninterrupted_run_on_four_ranks() {
    assert_resumed_run_matches("four_ranks", [2, 2, 1]);
}

#[test]
fn every_kind_of_checkpoint_holds_the_clumps() {
    let mut case = Case::new("kinds", [1, 1, 1]);
    let expected = case.uninterrupted();
    for (checkpoint, format) in [
        (Checkpoint::StageOverride, "bincode"),
        (Checkpoint::StageEnd, "json"),
    ] {
        case.checkpoint = checkpoint;
        case.format = format;
        case.write_checkpoint();
        assert_same(&case.resumed(""), &expected, format);
    }
}

#[test]
fn a_restart_needs_the_plugin_that_loads_checkpoints_first() {
    let mut case = Case::new("order", [1, 1, 1]);
    case.print_last = true;
    case.write_checkpoint();
    let config = case.config(INSERT, "read = true", "steps = 10");
    let output = case.start(&config);
    let text = String::from_utf8_lossy(&output.stderr);
    let expected = "to be added after PrintPlugin or CorePlugins";
    assert!(
        !output.status.success() && text.contains(expected),
        "{text}"
    );
}
