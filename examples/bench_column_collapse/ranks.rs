//! The deposit file holds every grain once, in the same order on any number of ranks.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::process::Command;

const CASE: &str = "COLUMN_COLLAPSE_CONFIG";
const OUTPUT: &str = "COLUMN_COLLAPSE_OUTPUT";
/// Few enough to be placed fast.
const GRAINS: usize = 150;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[3, 1, 1], [1, 1, 3], [2, 1, 2]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[];

/// Runs the first 500 steps of both stages and returns the deposit file.
fn deposit([x, y, z]: [usize; 3]) -> String {
    let mut config = include_str!("config.toml").to_string();
    for (from, to) in [
        ("processors_x = 1", format!("processors_x = {x}")),
        ("processors_y = 1", format!("processors_y = {y}")),
        ("processors_z = 1", format!("processors_z = {z}")),
        ("count = 440", format!("count = {GRAINS}")),
        ("steps = 80000", "steps = 500".to_string()),
        ("steps = 200000", "steps = 500".to_string()),
    ] {
        assert!(config.contains(from), "{from}");
        config = config.replace(from, &to);
    }
    let dir = time_limit::new_dir("column_collapse");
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
    let bytes = std::fs::read(dir.join("data/column_collapse_results.csv")).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    String::from_utf8(bytes).unwrap()
}

fn grains(deposit: &str) -> Vec<f64> {
    let mut lines = deposit.lines();
    assert_eq!(lines.next(), Some("x,y,z,radius"));
    let rows: Vec<&str> = lines.collect();
    assert_eq!(rows.len(), GRAINS);
    rows.iter()
        .flat_map(|row| row.split(','))
        .map(|value| value.parse().unwrap())
        .collect()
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
fn the_deposit_is_the_same_on_any_number_of_ranks() {
    let serial = grains(&deposit([1, 1, 1]));
    assert_eq!(serial.len(), 4 * GRAINS);
    for &layout in LAYOUTS {
        let file = deposit(layout);
        assert!(file == deposit(layout), "{layout:?}: two runs differ");
        for (i, (a, b)) in grains(&file).iter().zip(&serial).enumerate() {
            let (row, column) = (i / 4, i % 4);
            assert!(
                (a - b).abs() < 1e-9,
                "{layout:?}, row {row}, column {column}: {a}, not {b}"
            );
        }
    }
}
