//! Particles inserted at the start must not overlap, whichever block, face or rank they meet at.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::path::Path;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

#[path = "time_limit.rs"]
mod time_limit;

const CASE: &str = "INSERTION_CONFIG";
const BOX: f64 = 0.04;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [4, 1, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Position and radius of each particle by tag.
type Spheres = BTreeMap<u32, [f64; 4]>;

/// One `[[particles.insert]]` block that fills a cube, with the default seed.
fn block(count: usize, radius: f64, [low, high]: [f64; 2]) -> String {
    format!(
        r#"
[[particles.insert]]
material = "glass"
count = {count}
radius = {radius}
density = 2500.0
region = {{ type = "block", min = [{low}, {low}, {low}], max = [{high}, {high}, {high}] }}
"#
    )
}

fn insert(blocks: &str, boundary: &str, grid: [usize; 3]) -> Spheres {
    let (output, spheres) = start(blocks, boundary, grid);
    assert!(output.status.success(), "{}", messages(&output));
    spheres
}

fn messages(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// Starts a run of one step; there are no particles if it stops early.
fn start(blocks: &str, boundary: &str, grid: [usize; 3]) -> (Output, Spheres) {
    static RUNS: AtomicUsize = AtomicUsize::new(0);
    let run = RUNS.fetch_add(1, Ordering::Relaxed);
    let name = format!("insertion_overlaps_{}_{run}", std::process::id());
    let dir = std::env::temp_dir().join(name);
    let result = start_in(&dir, blocks, boundary, grid);
    std::fs::remove_dir_all(&dir).unwrap();
    result
}

fn start_in(dir: &Path, blocks: &str, boundary: &str, [x, y, z]: [usize; 3]) -> (Output, Spheres) {
    let config = format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_high = {BOX}
y_high = {BOX}
z_high = {BOX}
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
bin_size = 0.005

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
{blocks}
[[run]]
dt = 1.0e-12
steps = 1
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
    std::fs::create_dir_all(dir).unwrap();
    let output = time_limit::output(
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, config)
            .env("INSERTION_OUTPUT", dir),
    );
    let mut spheres = Spheres::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap_or_default();
        for line in text.lines() {
            let row: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
            let sphere = row[1..].try_into().unwrap();
            assert!(spheres.insert(row[0] as u32, sphere).is_none());
        }
    }
    (output, spheres)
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
        output_dir: std::env::var("INSERTION_OUTPUT").ok(),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins);
    app.add_update_system(
        |atoms: Res<Atom>, comm: Res<CommResource>| {
            let rows: String = (0..atoms.nlocal() as usize)
                .map(|i| {
                    let [x, y, z] = atoms.pos[i];
                    format!(
                        "{} {x:e} {y:e} {z:e} {:e}\n",
                        atoms.tag[i], atoms.cutoff_radius[i]
                    )
                })
                .collect();
            let dir = std::env::var("INSERTION_OUTPUT").unwrap();
            std::fs::write(format!("{dir}/{}", comm.rank()), rows).unwrap();
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// Smallest distance between two centres over their contact distance.
fn closest(spheres: &Spheres, periodic: bool) -> f64 {
    let rows: Vec<_> = spheres.values().collect();
    let mut closest = f64::INFINITY;
    for (n, a) in rows.iter().enumerate() {
        for b in &rows[..n] {
            let gap = (0..3).map(|d| {
                let gap = a[d] - b[d];
                gap - if periodic {
                    BOX * (gap / BOX).round()
                } else {
                    0.0
                }
            });
            let distance = gap.map(|x| x * x).sum::<f64>().sqrt();
            closest = closest.min(distance / (a[3] + b[3]));
        }
    }
    closest
}

fn assert_no_overlap(blocks: &str, count: usize, limit: f64) {
    let serial = insert(blocks, "periodic", [1, 1, 1]);
    for &grid in LAYOUTS {
        let spheres = insert(blocks, "periodic", grid);
        assert_eq!(spheres.len(), count, "{grid:?}");
        assert_eq!(spheres, serial, "{grid:?}");
        let closest = closest(&spheres, true);
        assert!(closest >= limit, "{grid:?}: closest pair at {closest}");
    }
}

#[test]
fn blocks_with_one_region_and_seed_do_not_overlap() {
    let inside = [0.002, 0.038];
    let equal = block(100, 0.001, inside).repeat(2);
    assert_no_overlap(&equal, 200, 0.9995);
    let mixed = block(400, 0.0005, inside) + &block(40, 0.002, inside);
    assert_no_overlap(&mixed, 440, 0.9995);
}

#[test]
fn a_block_does_not_overlap_itself_across_periodic_faces() {
    assert_no_overlap(&block(2500, 0.001, [0.0, BOX]), 2500, 1.0 - 1.0e-6);
}

#[test]
fn blocks_apart_from_faces_and_other_blocks_keep_their_particles() {
    let first = block(100, 0.001, [0.002, 0.019]);
    let second = block(100, 0.001, [0.021, 0.038]);
    let fixed = insert(&first, "fixed", [1, 1, 1]);
    assert_eq!(insert(&first, "periodic", [1, 1, 1]), fixed);
    let both = insert(&(first + &second), "periodic", [1, 1, 1]);
    assert!(fixed.iter().all(|(tag, sphere)| both[tag] == *sphere));
    // The same seed gives the second block the pattern of the first, 19 mm further on.
    for (n, (tag, sphere)) in fixed.iter().enumerate() {
        let moved = both[&(tag + fixed.len() as u32)];
        let error = (0..3).map(|d| (moved[d] - sphere[d] - 0.019).abs());
        assert!(error.fold(0.0, f64::max) < 1.0e-8, "particle {n}");
    }
}

#[test]
fn a_second_block_may_press_its_particle_against_the_first() {
    let spot = |x: f64| block(1, 0.001, [x, x + 1.0e-9]);
    let step = 0.9996 * 0.002 / 3.0_f64.sqrt();
    let pair = insert(&(spot(0.02) + &spot(0.02 + step)), "periodic", [1, 1, 1]);
    assert_eq!(pair.len(), 2);
    assert!(closest(&pair, true) < 1.0);
}

#[test]
fn a_block_that_another_one_leaves_no_room_stops_the_run() {
    let spot = |x: f64| block(1, 0.001, [x, x + 1.0e-9]);
    let pair = spot(0.02) + &spot(0.02 + 0.85 * 0.002 / 3.0_f64.sqrt());
    let inside = [0.01, 0.03];
    let elsewhere = block(5, 0.0005, [0.001, 0.005]);
    let full = elsewhere + &block(400, 0.001, inside) + &block(2000, 0.0015, inside);
    for &grid in LAYOUTS {
        for (blocks, expected) in [
            (
                &pair,
                &[
                    "block 2 (glass, radius 0.001)",
                    "only 0 of 1 particles",
                    "block 1 (glass, radius 0.001)",
                ],
            ),
            (
                &full,
                &[
                    "block 3 (glass, radius 0.0015)",
                    "of 2000 particles",
                    "block 2 (glass, radius 0.001)",
                ],
            ),
        ] {
            let (output, spheres) = start(blocks, "periodic", grid);
            let text = messages(&output);
            assert!(!output.status.success(), "{grid:?}: {text}");
            assert!(spheres.is_empty(), "{grid:?}");
            for part in expected {
                assert!(text.contains(part), "{grid:?}: no {part:?} in {text}");
            }
        }
    }
}

#[test]
fn a_block_that_is_too_full_by_itself_only_warns() {
    let spot = block(2, 0.001, [0.02, 0.02 + 1.0e-9]);
    let far = block(5, 0.001, [0.002, 0.012]);
    for (blocks, placed) in [(spot.clone(), 1), (far + &spot, 6)] {
        let (output, spheres) = start(&blocks, "periodic", [1, 1, 1]);
        let text = messages(&output);
        assert!(output.status.success(), "{text}");
        assert_eq!(spheres.len(), placed);
        assert!(text.contains("Could only insert 1/2 particles"), "{text}");
    }
}

#[test]
fn a_checkpoint_replaces_blocks_that_do_not_fit() {
    let spot = |x: f64| block(1, 0.001, [x, x + 1.0e-9]);
    // The rate block after the refused one still adds its particles.
    let rate = block(1, 0.0005, [0.005, 0.01]).replace("count = 1", "rate = 3");
    let resumed = spot(0.02).repeat(2) + &rate + "[restart]\nread = true\n";
    for &grid in LAYOUTS {
        let name = format!("insertion_resume_{}_{grid:?}", std::process::id());
        let dir = std::env::temp_dir().join(name);
        let (output, _) = start_in(&dir, &resumed, "periodic", grid);
        assert!(!output.status.success(), "no checkpoint: {grid:?}");
        let written = spot(0.02) + &spot(0.03) + "[restart]\ninterval = 1\n";
        let (output, before) = start_in(&dir, &written, "periodic", grid);
        assert!(output.status.success(), "{}", messages(&output));
        let (output, after) = start_in(&dir, &resumed, "periodic", grid);
        assert!(output.status.success(), "{grid:?}: {}", messages(&output));
        assert_eq!((before.len(), after.len()), (2, 5), "{grid:?}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
