//! A stage after the first can insert particles: with new tags, and next to particles whose copies
//! across faces and ranks exist already.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const CASE: &str = "LATER_INSERTION_CONFIG";
const OUTPUT: &str = "LATER_INSERTION_OUTPUT";
/// Steps of every stage.
const STEPS: usize = 40;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [1, 2, 2]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Position by tag at the end of the run; fails if two particles have the same tag.
type Particles = BTreeMap<u32, [f64; 3]>;

/// Runs a first stage with 150 particles, then one stage for each of `later`.
fn run(later: &[&str], boundary: &str, [x, y, z]: [usize; 3]) -> Particles {
    static RUNS: AtomicUsize = AtomicUsize::new(0);
    let run = RUNS.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("later_insertion_{}_{run}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("p.csv"),
        "x,y,z\n0.31,0.31,0.95\n0.62,0.31,0.95\n0.31,0.62,0.95\n",
    )
    .unwrap();
    let stage =
        |more: &str| format!("[[run]]\ndt = 1.0e-4\nsteps = {STEPS}\nthermo = 20\n{more}\n");
    let stages: String = later.iter().map(|more| stage(more)).collect();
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
bin_size = 0.1

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
friction = 0.5

[[particles.insert]]
material = "glass"
count = 150
radius = 0.04
density = 2500.0
velocity = 1.0
region = {{ type = "block", min = [0.0, 0.0, 0.0], max = [1.0, 1.0, 0.7] }}
{}{stages}"#,
        stage("")
    )
    .replace("p.csv", dir.join("p.csv").to_str().unwrap());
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
    let output = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(OUTPUT, &dir)
        .output()
        .expect("start the child simulation");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "{boundary} {ranks} ranks: {stderr}"
    );
    let mut particles = Particles::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap();
        for line in text.lines() {
            let row: Vec<f64> = line.split(' ').map(|v| v.parse().unwrap()).collect();
            let previous = particles.insert(row[0] as u32, [row[1], row[2], row[3]]);
            assert!(
                previous.is_none(),
                "{boundary} {ranks} ranks: two particles have tag {}",
                row[0]
            );
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
    particles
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
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins);
    app.add_update_system(
        |atoms: Res<Atom>, comm: Res<CommResource>| {
            let rows: Vec<String> = (0..atoms.nlocal() as usize)
                .map(|i| {
                    let [x, y, z] = atoms.pos[i];
                    format!("{} {x:e} {y:e} {z:e}", atoms.tag[i])
                })
                .collect();
            let file = format!("{}/{}", std::env::var(OUTPUT).unwrap(), comm.rank());
            std::fs::write(file, rows.join("\n")).unwrap();
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

const RANDOM: &str = r#"
[[run.particles.insert]]
material = "glass"
count = 20
radius = 0.02
density = 2500.0
region = { type = "block", min = [0.1, 0.1, 0.85], max = [0.9, 0.9, 0.9] }
"#;

const FILE: &str = r#"
[[run.particles.insert]]
source = "file"
format = "csv"
file = "p.csv"
material = "glass"
radius = 0.01
density = 2500.0
columns = { x = 0, y = 1, z = 2 }
"#;

/// Largest distance between the particles with the same tag, across periodic faces.
fn difference(a: &Particles, b: &Particles) -> f64 {
    assert!(a.keys().eq(b.keys()), "other tags");
    let distance = |(p, q): (&[f64; 3], &[f64; 3])| {
        let off = |d: usize| (p[d] - q[d] - (p[d] - q[d]).round()).abs();
        off(0).max(off(1)).max(off(2))
    };
    a.values().zip(b.values()).map(distance).fold(0.0, f64::max)
}

#[test]
fn later_stages_give_new_tags_to_their_particles() {
    for boundary in ["fixed", "periodic"] {
        let mut serial = None;
        for &grid in LAYOUTS {
            let particles = run(&[RANDOM, FILE], boundary, grid);
            // Some of the first particles may have left a fixed box.
            let new: Vec<u32> = particles
                .keys()
                .copied()
                .filter(|&tag| tag >= 150)
                .collect();
            assert_eq!(new, (150..173).collect::<Vec<_>>(), "{boundary} {grid:?}");
            let serial = serial.get_or_insert_with(|| particles.clone());
            let off = difference(&particles, serial);
            assert!(off < 1.0e-4, "{boundary} {grid:?}: {off}");
        }
    }
}

#[test]
fn a_later_stage_that_keeps_no_particle_changes_nothing() {
    let outside = RANDOM.replace("0.85]", "1.85]").replace("0.9]", "1.9]");
    assert_ne!(outside, RANDOM);
    for &grid in LAYOUTS {
        let expected = run(&[""], "periodic", grid);
        let off = difference(&run(&[&outside], "periodic", grid), &expected);
        assert!(off < 1.0e-6, "{grid:?}: {off}");
    }
}
