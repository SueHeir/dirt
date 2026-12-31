//! The time limit of the MPI tests, with scripts in the place of `mpirun`.
#![cfg(unix)]

use std::os::unix::fs::PermissionsExt;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;
use std::process::Command;
use std::time::{Duration, Instant};

#[allow(dead_code)] // The other tests use `output`.
#[path = "time_limit.rs"]
mod time_limit;

/// A script `name` in its own folder, which can count its starts in the file `starts`.
fn script(case: &str, name: &str, text: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("time_limit_{case}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join(name);
    let text = format!(
        "#!/bin/sh\ncd {}\necho x >> starts\n{text}\n",
        dir.display()
    );
    std::fs::write(&file, text).unwrap();
    std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o755)).unwrap();
    file
}

/// The result, or the message of the failure, and the number of starts.
fn run(file: &PathBuf, limit: u64) -> (Result<(i32, String), String>, usize) {
    let run = || {
        let (limit, quiet) = (Duration::from_secs(limit), Duration::from_secs(2));
        time_limit::output_within(&mut Command::new(file), limit, quiet)
    };
    let result = catch_unwind(AssertUnwindSafe(run));
    let starts = std::fs::read_to_string(file.with_file_name("starts")).unwrap();
    std::fs::remove_dir_all(file.parent().unwrap()).unwrap();
    let result = result
        .map(|output| {
            let text = String::from_utf8(output.stdout).unwrap();
            (output.status.code().unwrap(), text)
        })
        .map_err(|panic| *panic.downcast::<String>().unwrap());
    (result, starts.lines().count())
}

#[test]
fn an_mpirun_that_hangs_without_ranks_is_started_once_more() {
    let text = "[ $(wc -l < starts) = 1 ] && exec sleep 50\necho second; exit 3";
    let (result, starts) = run(&script("once", "mpirun", text), 60);
    assert_eq!((result, starts), (Ok((3, "second\n".to_string())), 2));
}

#[test]
fn an_mpirun_that_hangs_twice_fails_and_is_named() {
    let (result, starts) = run(&script("twice", "mpirun", "echo text; exec sleep 50"), 60);
    let message = result.unwrap_err();
    assert!(
        message.contains("is mpirun, which hangs twice"),
        "{message}"
    );
    assert!(message.contains("text"), "{message}");
    assert_eq!(starts, 2);
}

#[test]
fn a_rank_that_still_runs_at_the_limit_fails_at_once() {
    let start = Instant::now();
    let (result, starts) = run(
        &script(
            "rank",
            "mpirun",
            "trap 'kill $!; exit 1' TERM\nsleep 40 &\nwait",
        ),
        6,
    );
    let message = result.unwrap_err();
    assert!(message.contains("did not end within 6s"), "{message}");
    assert!(start.elapsed() < Duration::from_secs(30));
    assert_eq!(starts, 1);
}

#[test]
fn another_program_that_hangs_is_not_started_again() {
    let (result, starts) = run(&script("other", "program", "exec sleep 50"), 4);
    assert!(result.unwrap_err().contains("did not end within 4s"));
    assert_eq!(starts, 1);
}
