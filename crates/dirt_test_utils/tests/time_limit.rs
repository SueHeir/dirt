//! The time limit of the MPI tests, with scripts in the place of `mpirun`.
#![cfg(unix)]

use std::os::unix::fs::PermissionsExt;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::PathBuf;
use std::process::Command;
use std::time::{Duration, Instant};

use dirt_test_utils::time_limit;

/// A script `name` in its own folder, which counts its starts in the file `starts` and writes to
/// the folder `work`.
fn script(case: &str, name: &str, text: &str) -> PathBuf {
    let dir = time_limit::new_dir(&format!("time_limit_{case}"));
    std::fs::create_dir(dir.join("work")).unwrap();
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
        let work = file.with_file_name("work");
        time_limit::output_within(&mut Command::new(file), &work, limit, quiet)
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
fn an_mpirun_that_hangs_without_ranks_is_started_again() {
    for hangs in [1, 2] {
        let text = format!("[ $(wc -l < starts) -le {hangs} ] && exec sleep 50\necho last; exit 3");
        let (result, starts) = run(&script("again", "mpirun", &text), 60);
        assert_eq!((result, starts), (Ok((3, "last\n".to_string())), hangs + 1));
    }
}

#[test]
fn an_mpirun_that_hangs_three_times_fails_and_is_named() {
    let (result, starts) = run(&script("three", "mpirun", "echo text; exec sleep 50"), 60);
    let message = result.unwrap_err();
    assert!(
        message.contains("is mpirun, which hung 3 times"),
        "{message}"
    );
    assert!(message.contains("text"), "{message}");
    assert_eq!(starts, 3);
}

/// What Open MPI prints, in the error output.
const NOT_STARTED: &str =
    "echo \"The PMIx server's listener thread failed to start. We cannot\" >&2";

#[test]
fn an_mpirun_that_cannot_start_is_started_again() {
    let text = format!("[ $(wc -l < starts) -le 2 ] && {{ {NOT_STARTED}; exit 213; }}\necho last");
    let (result, starts) = run(&script("start", "mpirun", &text), 60);
    assert_eq!((result, starts), (Ok((0, "last\n".to_string())), 3));
}

#[test]
fn other_ends_of_mpirun_are_final() {
    for (case, text, code, starts) in [
        ("never", format!("{NOT_STARTED}; exit 213"), 213, 3),
        (
            "error",
            "echo The job failed to start >&2; exit 213".into(),
            213,
            1,
        ),
        ("empty", "exit 0".into(), 0, 1),
        ("good", NOT_STARTED.into(), 0, 1),
    ] {
        let (result, count) = run(&script(case, "mpirun", &text), 60);
        assert_eq!(
            (result, count),
            (Ok((code, String::new())), starts),
            "{case}"
        );
    }
}

/// The real `mpirun`, with the order that makes Open MPI 5 change the stream.
#[test]
fn a_message_in_pieces_is_found_whole() {
    if Command::new("mpirun").arg("--version").output().is_err() {
        return; // Builds without MPI are tested on machines that do not have it.
    }
    let pieces = "[ \"$OMPI_COMM_WORLD_RANK\" = 0 ] || exit 0\n\
                  printf 'a whole message' >&2; sleep 0.1; echo row; sleep 0.1; echo >&2";
    let mut command = Command::new("mpirun");
    command.args(["--oversubscribe", "-n", "2", "sh", "-c", pieces]);
    let output = time_limit::output_without_files(&mut command);
    let text = time_limit::text(&output);
    assert_eq!(text.matches("a whole message").count(), 1, "{output:?}");
    assert!(text.contains("row"), "{output:?}");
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

#[test]
fn a_failure_of_an_earlier_start_is_not_hidden_by_the_last() {
    for (start, sign) in [
        (1, "thread 'child' panicked at"),
        (2, "rank 1 exited on signal 11"),
    ] {
        let text = format!(
            "[ $(wc -l < starts) = {start} ] && echo \"{sign}\" >&2\n\
             [ $(wc -l < starts) -le 2 ] && exec sleep 50\nexit 0"
        );
        let (result, starts) = run(&script("hidden", "mpirun", &text), 60);
        let message = result.unwrap_err();
        assert!(
            message.contains("failed, and passed when it was repeated"),
            "{message}"
        );
        assert!(message.contains(sign), "{message}");
        assert_eq!(starts, 3);
    }
}

#[test]
fn each_start_finds_the_files_of_the_first() {
    let text = "cat work/old work/new\necho changed > work/old; echo made > work/new\n\
                [ $(wc -l < starts) -le 2 ] && exec sleep 50\nexit 0";
    let file = script("files", "mpirun", text);
    std::fs::write(file.with_file_name("work").join("old"), "before\n").unwrap();
    let (result, starts) = run(&file, 60);
    assert_eq!((result, starts), (Ok((0, "before\n".to_string())), 3));
}

#[test]
fn two_folders_of_the_same_name_differ() {
    let dirs = [(); 2].map(|()| time_limit::new_dir("time_limit_same"));
    assert_ne!(dirs[0], dirs[1]);
    for dir in dirs {
        std::fs::remove_dir(dir).unwrap();
    }
}
