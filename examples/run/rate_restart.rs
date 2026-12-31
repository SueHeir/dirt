//! A resumed run must continue `rate` insertion as if it had not been interrupted.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::Command;

#[path = "time_limit.rs"]
mod time_limit;

const CASE: &str = "RATE_RESTART_CONFIG";
const OUTPUT: &str = "RATE_RESTART_OUTPUT";
const STEPS: usize = 400;
/// Lets the child add `PrintPlugin`, which loads checkpoints, after the other plugins.
const PRINT_LAST: &str = "RATE_RESTART_PRINT_LAST";

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Position and velocity of each particle by tag.
type Particles = BTreeMap<u32, [f64; 6]>;

/// Two blocks near the low x face, so that other ranks have no particles.
const BLOCKS: &str = r#"
[[particles.insert]]
material = "glass"
radius = 0.0005
density = 2500.0
velocity_y = 0.5
rate = 8
rate_interval = 50
rate_limit = 44
region = { type = "block", min = [0.001, 0.001, 0.001], max = [0.009, 0.019, 0.009] }

[[particles.insert]]
material = "glass"
radius = 0.0004
density = 2500.0
velocity_y = -0.5
rate = 5
rate_interval = 70
rate_start = 10
rate_limit = 12
region = { type = "block", min = [0.001, 0.001, 0.011], max = [0.009, 0.019, 0.019] }
"#;

struct Case {
    grid: [usize; 3],
    dir: PathBuf,
}

impl Case {
    fn new(name: &str, grid: [usize; 3]) -> Self {
        let ranks: usize = grid.iter().product();
        let dir = format!("rate_restart_{name}_{ranks}_{}", std::process::id());
        let dir = std::env::temp_dir().join(dir);
        std::fs::create_dir_all(&dir).unwrap();
        Case { grid, dir }
    }

    /// Runs `steps` steps and returns the particles and what the run printed.
    fn run(&self, blocks: &str, restart: &str, steps: usize) -> (Particles, String) {
        let (success, particles, text) = self.start(blocks, restart, steps, false);
        assert!(success, "{text}");
        (particles, text)
    }

    fn start(
        &self,
        blocks: &str,
        restart: &str,
        steps: usize,
        print_last: bool,
    ) -> (bool, Particles, String) {
        let [x, y, z] = self.grid;
        let config = format!(
            r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_high = 0.04
y_high = 0.02
z_high = 0.02

[neighbor]
bin_size = 0.004

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
{blocks}
[restart]
format = "json"
{restart}

[[run]]
dt = 1.0e-6
steps = {steps}
"#
        );
        let exe = std::env::current_exe().expect("test executable path");
        let ranks = x * y * z;
        let mut command = Command::new(if ranks == 1 {
            exe.as_os_str()
        } else {
            "mpirun".as_ref()
        });
        if ranks > 1 {
            command.args(["--oversubscribe", "-n", &ranks.to_string()]);
            command.arg(&exe);
        }
        let output = time_limit::output(
            command
                .args(["--exact", "child", "--ignored", "--nocapture"])
                .env(CASE, config)
                .env(OUTPUT, &self.dir)
                .envs(print_last.then_some((PRINT_LAST, "1"))),
        );
        let text = String::from_utf8_lossy(&output.stdout).into_owned()
            + &String::from_utf8_lossy(&output.stderr);
        let mut particles = Particles::new();
        if !output.status.success() {
            return (false, particles, text);
        }
        for rank in 0..ranks {
            let rows = std::fs::read_to_string(self.dir.join(format!("state_{rank}"))).unwrap();
            for line in rows.lines() {
                let row: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
                let state = row[1..].try_into().unwrap();
                let previous = particles.insert(row[0] as u32, state);
                assert!(previous.is_none(), "tag {} exists twice", row[0]);
            }
        }
        (true, particles, text)
    }

    /// Resumes from a checkpoint of step `step` and compares with the uninterrupted run.
    fn assert_resumes(&self, step: usize, prepare: impl Fn(&Self)) -> String {
        let (expected, _) = self.run(BLOCKS, "", STEPS);
        assert_eq!(expected.len(), 44 + 12);
        let _ = std::fs::remove_dir_all(self.dir.join("restart"));
        // Step 0 is the first step, so the checkpoint of `step` holds `step + 1` steps.
        self.run(BLOCKS, &format!("interval = {step}"), step + 1);
        prepare(self);
        let (resumed, text) = self.run(BLOCKS, "read = true", STEPS - step - 1);
        let what = format!("{:?}, step {step}", self.grid);
        let tags = |particles: &Particles| particles.keys().copied().collect::<Vec<_>>();
        assert_eq!(tags(&resumed), tags(&expected), "{what}");
        let tolerance = f64::max(1.0e-12, 10.0 * Real::EPSILON as f64);
        for (tag, state) in &resumed {
            for (a, b) in state.iter().zip(&expected[tag]) {
                assert!((a - b).abs() < tolerance, "{what}: {tag}: {a} and {b}");
            }
        }
        text
    }

    /// Changes the checkpoint of every rank to the format without insertion records.
    fn remove_records(&self) {
        for entry in std::fs::read_dir(self.dir.join("restart")).unwrap() {
            let path = entry.unwrap().path();
            let text = std::fs::read_to_string(&path).unwrap();
            let (head, tail) = text.split_once("\"atom_data_buffers\":[[").unwrap();
            let (column, tail) = tail.split_once(']').unwrap();
            let mut values: Vec<&str> = column.split(',').collect();
            if let Some(radius) = values[0].strip_prefix('-') {
                let extra: f64 = values[17].parse().unwrap();
                values.drain(17..18 + extra as usize);
                values[0] = radius;
            }
            let column = values.join(",");
            let text = format!("{head}\"atom_data_buffers\":[[{column}]{tail}");
            std::fs::write(path, text).unwrap();
        }
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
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
        output_dir: std::env::var(OUTPUT).ok(),
    });
    if std::env::var(PRINT_LAST).is_ok() {
        app.add_plugins(CommunicationPlugin)
            .add_plugins(DomainPlugin)
            .add_plugins(NeighborPlugin)
            .add_plugins(GroupPlugin)
            .add_plugins(RunPlugin)
            .add_plugins(GranularDefaultPlugins)
            .add_plugins(PrintPlugin);
    } else {
        app.add_plugins(CorePlugins)
            .add_plugins(GranularDefaultPlugins);
    }
    app.add_update_system(
        |atoms: Res<Atom>, comm: Res<CommResource>| {
            let rows: String = (0..atoms.nlocal() as usize)
                .map(|i| {
                    let ([x, y, z], [u, v, w]) = (atoms.pos[i], atoms.vel[i]);
                    format!("{} {x:e} {y:e} {z:e} {u:e} {v:e} {w:e}\n", atoms.tag[i])
                })
                .collect();
            let dir = std::env::var(OUTPUT).unwrap();
            std::fs::write(format!("{dir}/state_{}", comm.rank()), rows).unwrap();
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

#[test]
fn a_checkpoint_on_or_between_insertion_steps_continues_the_run() {
    for &grid in LAYOUTS {
        for step in [100, 120, 280] {
            Case::new("resume", grid).assert_resumes(step, |_| ());
        }
    }
}

#[test]
fn a_run_that_is_resumed_twice_continues_the_run() {
    let case = Case::new("twice", [1, 1, 1]);
    let (expected, _) = case.run(BLOCKS, "", STEPS);
    case.run(BLOCKS, "interval = 100", 101);
    // The resumed run writes its checkpoint in step 150, after 151 steps.
    case.run(BLOCKS, "read = true\ninterval = 150", 51);
    let (resumed, _) = case.run(BLOCKS, "read = true", STEPS - 151);
    let tolerance = f64::max(1.0e-12, 10.0 * Real::EPSILON as f64);
    assert_eq!(resumed.len(), expected.len());
    for (tag, state) in &resumed {
        let error = (0..6).map(|k| (state[k] - expected[tag][k]).abs());
        assert!(error.fold(0.0, f64::max) < tolerance, "tag {tag}");
    }
}

#[test]
fn a_checkpoint_without_insertion_records_still_loads_and_says_so() {
    for &grid in LAYOUTS {
        let case = Case::new("old", grid);
        let text = case.assert_resumes(100, Case::remove_records);
        let expected = "does not record how many particles rate insertion has added";
        assert!(text.contains(expected), "{text}");
        assert!(text.contains("24 of at most 44"), "{text}");
    }
}

#[test]
fn a_block_that_is_new_at_a_restart_starts_at_zero() {
    let case = Case::new("new_block", [1, 1, 1]);
    let first = BLOCKS.find("[[").unwrap()..BLOCKS.rfind("[[").unwrap();
    case.run(&BLOCKS[first], "interval = 100", 101);
    let (particles, _) = case.run(BLOCKS, "read = true", STEPS);
    assert_eq!(particles.len(), 44 + 12);
}

#[test]
fn a_restart_needs_the_plugin_that_loads_checkpoints_first() {
    for &grid in LAYOUTS {
        let case = Case::new("order", grid);
        let (success, _, text) = case.start(BLOCKS, "interval = 100", 101, true);
        assert!(success, "a run without a restart may use any order: {text}");
        let (success, _, text) = case.start(BLOCKS, "read = true", 10, true);
        let expected = "needs DemAtomInsertPlugin to be added after PrintPlugin or CorePlugins";
        assert!(!success && text.contains(expected), "{grid:?}: {text}");
    }
}

#[test]
fn blocks_that_differ_only_in_velocity_keep_their_counts() {
    let block = |velocity: f64, limit: usize| {
        format!(
            r#"
[[particles.insert]]
material = "glass"
radius = 0.0005
density = 2500.0
velocity_y = {velocity:?}
rate = 4
rate_interval = 10
rate_limit = {limit}
region = {{ type = "block", min = [0.001, 0.001, 0.001], max = [0.019, 0.019, 0.019] }}
"#
        )
    };
    let case = Case::new("velocity", [1, 1, 1]);
    let (_, text) = case.run(&(block(0.5, 40) + &block(-0.5, 16)), "interval = 200", 201);
    assert!(!text.contains("same material"), "{text}");
    let (particles, _) = case.run(&(block(-0.5, 16) + &block(0.5, 40)), "read = true", 100);
    assert_eq!(particles.len(), 56);
    let (_, text) = case.run(&(block(0.5, 40) + &block(0.5, 16)), "", 1);
    assert!(
        text.contains("rate blocks 1 and 2 have the same material"),
        "{text}"
    );
}

#[test]
fn a_checkpoint_before_the_first_particle_needs_no_warning() {
    let late = BLOCKS[BLOCKS.rfind("[[").unwrap()..].replace("rate_start = 10", "rate_start = 150");
    for &grid in LAYOUTS {
        let case = Case::new("empty", grid);
        case.run(&late, "interval = 100", 101);
        let (particles, text) = case.run(&late, "read = true", STEPS);
        assert_eq!(particles.len(), 12, "{grid:?}");
        assert!(!text.contains("WARNING: the checkpoint"), "{text}");
    }
}
