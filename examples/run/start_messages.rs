//! Particles that are dropped or do not fit at the start must be reported once, with the number
//! that is really there, on any rank layout.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const CASE: &str = "START_MESSAGES_CONFIG";
const OUTPUT: &str = "START_MESSAGES_OUTPUT";
/// Runs without the plugin that inserts single particles.
const ONLY_CLUMPS: &str = "START_MESSAGES_ONLY_CLUMPS";

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [1, 2, 2]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

struct Run {
    /// Atoms on all ranks after each step.
    atoms: Vec<usize>,
    text: String,
}

/// Runs four steps in a box of size 1 with the files of `dir`.
fn run_in(
    dir: &std::path::Path,
    inserts: &str,
    boundary: &str,
    restart: &str,
    [x, y, z]: [usize; 3],
) -> Run {
    std::fs::create_dir_all(dir).unwrap();
    std::fs::write(
        dir.join("p.csv"),
        "x,y,z\n0.2,0.2,0.2\n0.5,0.5,1.2\n0.7,0.7,0.7\n",
    )
    .unwrap();
    let inserts = inserts.replace("p.csv", dir.join("p.csv").to_str().unwrap());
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
bin_size = 0.05

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5

[[clump.definitions]]
name = "pair"
spheres = [{{ offset = [-0.01, 0.0, 0.0], radius = 0.01 }}, {{ offset = [0.01, 0.0, 0.0], radius = 0.01 }}]
{inserts}
[restart]
{restart}

[run]
dt = 1.0e-9
steps = 4
thermo = 1
"#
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
    let output = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(OUTPUT, dir)
        .envs(
            inserts
                .starts_with(ONLY_CLUMPS_MARK)
                .then_some((ONLY_CLUMPS, "1")),
        )
        .output()
        .expect("start the child simulation");
    let text = String::from_utf8_lossy(&output.stdout).into_owned()
        + &String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{text}");
    let mut atoms = vec![0; 4];
    for rank in 0..ranks {
        for step in 0..4 {
            let count = std::fs::read_to_string(dir.join(format!("{rank}_{step}"))).unwrap();
            atoms[step] += count.parse::<usize>().unwrap();
        }
    }
    Run { atoms, text }
}

fn new_dir() -> std::path::PathBuf {
    static RUNS: AtomicUsize = AtomicUsize::new(0);
    let run = RUNS.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!("start_messages_{}_{run}", std::process::id()))
}

fn run(inserts: &str, boundary: &str, grid: [usize; 3]) -> Run {
    let dir = new_dir();
    let run = run_in(&dir, inserts, boundary, "", grid);
    std::fs::remove_dir_all(dir).unwrap();
    run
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
    app.add_plugins(CorePlugins);
    if std::env::var(ONLY_CLUMPS).is_ok() {
        app.add_plugins(DemAtomPlugin);
    } else {
        app.add_plugins(GranularDefaultPlugins);
    }
    app.add_plugins(ClumpPlugin);
    app.add_update_system(
        |atoms: Res<Atom>, comm: Res<CommResource>, mut step: Local<usize>| {
            let dir = std::env::var(OUTPUT).unwrap();
            let file = format!("{dir}/{}_{}", comm.rank(), *step);
            std::fs::write(file, atoms.nlocal().to_string()).unwrap();
            *step += 1;
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

const FILE: &str = r#"
[[particles.insert]]
source = "file"
format = "csv"
file = "p.csv"
material = "glass"
radius = 0.01
density = 2500.0
columns = { x = 0, y = 1, z = 2 }
"#;

/// A block between heights `low` and `high`, in an area of 0.8 by 0.8.
fn block(settings: &str, low: f64, high: f64) -> String {
    format!(
        r#"
[[particles.insert]]
material = "glass"
radius = 0.01
density = 2500.0
{settings}
region = {{ type = "block", min = [0.1, 0.1, {low:?}], max = [0.9, 0.9, {high:?}] }}
"#
    )
}

/// First line of a configuration that runs with [`ONLY_CLUMPS`].
const ONLY_CLUMPS_MARK: &str = "# only clumps\n";

fn clumps(count: usize, low: f64, high: f64) -> String {
    format!(
        r#"
[[clump.insert]]
definition = "pair"
count = {count}
density = 2500.0
material = "glass"
region = {{ type = "block", min = [0.1, 0.1, {low:?}], max = [0.9, 0.9, {high:?}] }}
"#
    )
}

fn assert_once(run: &Run, message: &str, what: &str) {
    let count = run.text.matches(message).count();
    assert_eq!(count, 1, "{what}: {message:?} in\n{}", run.text);
}

#[test]
fn dropped_particles_are_reported_once_with_the_number_left() {
    for &grid in LAYOUTS {
        for boundary in ["fixed", "periodic"] {
            let what = format!("{grid:?} {boundary}");
            let file = run(FILE, boundary, grid);
            assert_eq!(file.atoms[0], 2, "{what}");
            assert_once(
                &file,
                "DemAtomInsert: loaded 2 of 3 particles from CSV",
                &what,
            );
            assert_once(
                &file,
                "1 of 3 particles lie outside the box and were dropped",
                &what,
            );

            let random = run(&block("count = 200", 0.5, 1.5), boundary, grid);
            let kept = random.atoms[0];
            assert!((60..140).contains(&kept), "{what}: {kept}");
            let inserted = format!("DemAtomInsert: inserted {kept} of 200 particles");
            assert_once(&random, &inserted, &what);
            let dropped = 200 - kept;
            let dropped =
                format!("{dropped} of 200 particles lie outside the box and were dropped");
            assert_once(&random, &dropped, &what);
            assert_once(
                &random,
                "WARNING: [[particles.insert]] block 1 (glass, radius 0.01)",
                &what,
            );
        }
    }
}

#[test]
fn a_rate_block_reports_dropped_particles_once() {
    let settings = "rate = 20\nrate_interval = 1\nrate_limit = 60";
    for &grid in LAYOUTS {
        let run = run(&block(settings, 0.5, 1.5), "fixed", grid);
        let kept = run.atoms[3];
        assert!((10..50).contains(&kept), "{grid:?}: {kept}");
        assert_once(
            &run,
            "particles lie outside the box and were dropped",
            "rate",
        );
        let first = 20 - run.atoms[0];
        let message = format!("rate block 1 (glass, radius 0.01): {first} of 20 particles");
        assert_once(&run, &message, "rate");
        assert_once(&run, "registering rate-based insertion", "rate");
    }
}

#[test]
fn clumps_outside_the_box_are_reported_once() {
    for &grid in LAYOUTS {
        let run = run(&clumps(60, 0.5, 1.5), "fixed", grid);
        assert_eq!(run.atoms[0] % 2, 0);
        let kept = run.atoms[0] / 2;
        assert!((10..50).contains(&kept), "{grid:?}: {kept}");
        let inserted = format!("ClumpInsert: inserted {kept} of 60 'pair' clumps");
        assert_once(&run, &inserted, "clumps");
        let dropped = 60 - kept;
        let dropped = format!("{dropped} of 60 clumps lie outside the box and were dropped");
        assert_once(&run, &dropped, "clumps");
    }
    // A periodic box takes them in through its faces.
    let run = run(&clumps(60, 0.5, 1.5), "periodic", [1, 1, 1]);
    assert_eq!(run.atoms[0], 120);
    assert!(!run.text.contains("WARNING"), "{}", run.text);
}

#[test]
fn clumps_beyond_a_shrink_wrapped_face_are_kept() {
    let run = run(&clumps(40, 0.5, 1.5), "shrink-wrap", [1, 1, 1]);
    assert_eq!(run.atoms, [80; 4]);
    assert_once(&run, "ClumpInsert: inserted 40 'pair' clumps", "clumps");
    assert!(!run.text.contains("WARNING"), "{}", run.text);
    // Single particles there belong to no rank and are really dropped.
    let spheres = self::run(&block("count = 200", 0.5, 1.5), "shrink-wrap", [1, 1, 1]);
    let kept = spheres.atoms[0];
    assert!((60..140).contains(&kept), "{kept}");
    let inserted = format!("DemAtomInsert: inserted {kept} of 200 particles");
    assert_once(&spheres, &inserted, "spheres");
}

#[test]
fn clump_warnings_do_not_need_the_plugin_for_single_particles() {
    let full = clumps(3, 0.2, 0.200001).replace("0.1, 0.1", "0.2, 0.2");
    let full = full.replace("0.9, 0.9", "0.200001, 0.200001");
    let blocks = ONLY_CLUMPS_MARK.to_owned() + &full + &clumps(60, 0.5, 1.5);
    for &grid in LAYOUTS {
        let run = run(&blocks, "fixed", grid);
        let dropped = 61 - run.atoms[0] / 2;
        let message = format!("{dropped} of 60 clumps lie outside the box and were dropped");
        assert_once(
            &run,
            "WARNING: [[clump.insert]] block 1 ('pair'): only 1 of 3",
            "full",
        );
        assert_once(&run, &message, "dropped");
    }
}

#[test]
fn a_long_placement_says_so_while_it_runs() {
    let long = clumps(2, 0.2, 0.200001).replace("0.1, 0.1", "0.2, 0.2");
    let long = long.replace("0.9, 0.9", "0.200001, 0.200001");
    let sphere = block("count = 2", 0.5, 0.500001).replace("0.1, 0.1", "0.5, 0.5");
    let sphere = sphere.replace("0.9, 0.9", "0.500001, 0.500001");
    for &grid in LAYOUTS {
        let run = run(&(sphere.clone() + &long), "fixed", grid);
        assert_once(&run, "DemAtomInsert: still placing particles", "spheres");
        assert_once(
            &run,
            "ClumpInsert: still placing 'pair' clumps, 1 of 2",
            "clumps",
        );
    }
    let short = run(&clumps(20, 0.1, 0.9), "fixed", [1, 1, 1]);
    assert!(!short.text.contains("still placing"), "{}", short.text);
}

#[test]
fn a_block_that_is_too_full_is_reported_once_at_the_end_of_the_start() {
    // One place for spheres, and one for clumps far away from it.
    let spheres = block("count = 3", 0.5, 0.500001).replace("0.1, 0.1", "0.2, 0.2");
    let spheres = spheres.replace("0.9, 0.9", "0.200001, 0.200001");
    let pairs = clumps(2, 0.8, 0.800001).replace("0.1, 0.1", "0.7, 0.7");
    let pairs = pairs.replace("0.9, 0.9", "0.700001, 0.700001");
    for &grid in LAYOUTS {
        let run = run(&(spheres.clone() + &pairs), "periodic", grid);
        assert_eq!(run.atoms[0], 3, "{grid:?}");
        assert_once(
            &run,
            "block 1 (glass, radius 0.01): only 1 of 3 particles fit",
            "spheres",
        );
        assert_once(&run, "block 1 ('pair'): only 1 of 2 clumps fit", "clumps");
        assert_once(&run, "DemAtomInsert: inserted 1 of 3 particles", "spheres");
        assert_once(&run, "ClumpInsert: inserted 1 of 2 'pair' clumps", "clumps");
    }
}

#[test]
fn a_complete_start_and_a_resumed_run_have_no_warning() {
    for &grid in LAYOUTS {
        let complete = FILE.replace("p.csv", "all.csv") + &block("count = 50", 0.1, 0.9);
        let dir = new_dir();
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("all.csv");
        std::fs::write(&file, "x,y,z\n0.05,0.05,0.05\n").unwrap();
        let complete = complete.replace("all.csv", file.to_str().unwrap()) + &clumps(5, 0.1, 0.9);
        let written = run_in(&dir, &complete, "fixed", "interval = 1", grid);
        assert_eq!(written.atoms, [61; 4], "{grid:?}");
        assert!(!written.text.contains("WARNING"), "{}", written.text);
        assert_once(
            &written,
            "DemAtomInsert: loaded 1 particles from CSV",
            "file",
        );
        assert_once(&written, "DemAtomInsert: inserted 50 particles", "random");
        assert_once(&written, "ClumpInsert: inserted 5 'pair' clumps", "clumps");

        // The checkpoint replaces what the blocks of this run would report.
        let outside = block("count = 200", 0.5, 1.5) + &clumps(20, 0.5, 1.5);
        let resumed = run_in(&dir, &outside, "fixed", "read = true", grid);
        assert_eq!(resumed.atoms, [61; 4], "{grid:?}");
        assert!(!resumed.text.contains("WARNING"), "{}", resumed.text);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
