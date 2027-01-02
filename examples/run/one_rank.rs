//! A program for one rank stops on several ranks before it writes anything, with one message.
//!
//! The program under test is started by the other tests, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::process::{Command, Output};

const RESULTS: &str = "ONE_RANK_RESULTS";

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(results) = std::env::var(RESULTS) else {
        return;
    };
    let ranks = if cfg!(feature = "mpi_backend") {
        std::env::var("OMPI_COMM_WORLD_SIZE").unwrap_or("1".into())
    } else {
        "1".into()
    };
    let mut app = App::new();
    // A grid that fits, so that nothing else refuses the ranks.
    app.add_resource(Config::from_str(&format!(
        "[comm]\nprocessors_x = {ranks}\n[run]\nsteps = 1\ndt = 1.0e-6\n"
    )));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins).add_plugins(OneRankPlugin);
    std::fs::write(results, "written").unwrap();
}

/// The output of the program, and whether it got as far as its results file.
fn run(mut command: Command) -> (Output, bool) {
    let dir = time_limit::new_dir("one_rank");
    let results = dir.join("results");
    command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(RESULTS, &results);
    let output = time_limit::output(&mut command, &dir);
    let written = results.exists();
    std::fs::remove_dir_all(dir).unwrap();
    (output, written)
}

#[test]
fn one_rank_goes_on() {
    let (output, written) = run(Command::new(std::env::current_exe().unwrap()));
    assert!(output.status.success() && written, "{output:?}");
}

#[test]
#[cfg(feature = "mpi_backend")]
fn several_ranks_stop_with_one_message() {
    for ranks in ["2", "4"] {
        let mut command = Command::new("mpirun");
        command.args(["--oversubscribe", "-n", ranks]);
        command.arg(std::env::current_exe().unwrap());
        let (output, written) = run(command);
        let text = String::from_utf8_lossy(&output.stderr);
        let message = format!("runs on one rank only, not on {ranks}");
        assert!(!output.status.success() && !written, "{text}");
        assert_eq!(text.matches(&message).count(), 1, "{text}");
    }
}

/// Without MPI each process is alone, but `mpirun` starts several all the same.
#[test]
#[cfg(not(feature = "mpi_backend"))]
fn processes_of_mpirun_stop_without_mpi_too() {
    for (rank, messages, success) in [("0", 1, false), ("1", 0, true)] {
        let mut command = Command::new(std::env::current_exe().unwrap());
        command.env("OMPI_COMM_WORLD_SIZE", "2");
        command.env("OMPI_COMM_WORLD_RANK", rank);
        let (output, written) = run(command);
        let text = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success() == success && !written, "{text}");
        let found = text.matches("runs on one rank only, not on 2").count();
        assert_eq!(found, messages, "{text}");
    }
}
