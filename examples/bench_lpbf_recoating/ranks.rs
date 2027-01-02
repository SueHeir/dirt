//! The trace and the snapshots hold the powder of all ranks.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::fmt::Write;
use std::process::Command;

const CASE: &str = "LPBF_RECOATING_CONFIG";
const OUTPUT: &str = "LPBF_RECOATING_OUTPUT";

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[3, 1, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[];

/// Four layers of powder over the whole plate; the blade touches the upper ones at once.
fn powder() -> String {
    let mut rows = "x,y,z,r\n".to_string();
    for n in 0..1280 {
        let [i, j, k] = [n / 16, n / 4 % 4, n % 4].map(f64::from);
        // Each second layer is shifted, so that the grains roll.
        let x = 0.000633 + 7.6e-5 * i + 1.0e-5 * (k % 2.0);
        let (y, z) = (0.0001 + 2.6e-4 * j, 3.4e-5 + 6.8e-5 * k);
        writeln!(rows, "{x},{y},{z},{}", 3.1e-5 + 1.0e-6 * ((i + j) % 3.0)).unwrap();
    }
    rows
}

/// Runs the first steps of both stages; returns the rows of the trace and of the snapshots.
fn run([x, y, z]: [usize; 3]) -> [Vec<Vec<f64>>; 2] {
    let dir = time_limit::new_dir("lpbf_recoating");
    let file = dir.join("powder.csv");
    std::fs::write(&file, powder()).unwrap();
    let mut config = include_str!("config.toml").to_string();
    for (from, to) in [
        ("processors_x = 1", format!("processors_x = {x}")),
        ("processors_y = 1", format!("processors_y = {y}")),
        ("processors_z = 1", format!("processors_z = {z}")),
        (
            "examples/bench_lpbf_recoating/data/particles_escano67.csv",
            file.display().to_string(),
        ),
        ("steps = 160000", "steps = 200".into()),
        ("steps = 400000", "steps = 1001".into()),
        ("sample_interval = 1000", "sample_interval = 100".into()),
        ("snapshot_stride = 10", "snapshot_stride = 5".into()),
    ] {
        assert!(config.contains(from), "{from}");
        config = config.replace(from, &to);
    }
    let exe = std::env::current_exe().expect("test executable path");
    let mut command = Command::new("mpirun");
    command.args(["--oversubscribe", "-n", &(x * y * z).to_string()]);
    command.arg(&exe);
    if x * y * z == 1 {
        command = Command::new(&exe);
    }
    command
        .args(["--exact", "ranks::child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(OUTPUT, &dir);
    let output = time_limit::output(&mut command, &dir);
    assert!(
        output.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let files = ["recoating_trace.csv", "snapshots.csv"].map(|name| {
        let text = std::fs::read_to_string(dir.join("data").join(name)).unwrap();
        let rows = text.lines().skip(1);
        rows.map(|row| row.split(',').map(|value| value.parse().unwrap()).collect())
            .collect()
    });
    std::fs::remove_dir_all(dir).unwrap();
    files
}

#[test]
#[ignore = "started as a child process by the other test"]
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
    super::run(app);
}

#[test]
fn the_results_are_the_same_on_any_number_of_ranks() {
    let serial = run([1, 1, 1]);
    let grains = powder().lines().count() - 1;
    assert_eq!((serial[0].len(), serial[1].len()), (11, 3 * grains));
    let force = |row: &Vec<f64>| row[6].abs() + row[7].abs();
    assert!(
        serial[0].iter().any(|row| force(row) > 0.0),
        "the blade touches no grain"
    );
    for &layout in LAYOUTS {
        for (name, rows, expected) in run(layout)
            .iter()
            .zip(&serial)
            .zip(["trace", "snapshots"])
            .map(|((rows, expected), name)| (name, rows, expected))
        {
            assert_eq!(rows.len(), expected.len(), "{layout:?}: rows of the {name}");
            // Largest value of each column, for columns in which values cancel.
            let scale: Vec<f64> = (0..expected[0].len())
                .map(|c| {
                    expected
                        .iter()
                        .fold(0.0, |max: f64, row| max.max(row[c].abs()))
                })
                .collect();
            for (n, (row, expected)) in rows.iter().zip(expected).enumerate() {
                for (c, (a, b)) in row.iter().zip(expected).enumerate() {
                    assert!(
                        (a - b).abs() <= 1e-6 * scale[c],
                        "{layout:?}, {name}, row {n}, column {c}: {a}, not {b}"
                    );
                }
            }
        }
    }
}
