//! Folders for tests, and child processes with a time limit for tests on several ranks.

use std::fs::File;
use std::io::{ErrorKind, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, ExitStatus, Output, Stdio};
use std::time::{Duration, Instant};

/// Much longer than any of these runs takes on a busy machine.
const LIMIT: Duration = Duration::from_secs(300);
/// Time without a running rank after which `mpirun` itself hangs.
const QUIET: Duration = Duration::from_secs(60);
/// How often a hanging `mpirun` is started in all.
const STARTS: usize = 3;

/// Creates a folder that no other test uses.
///
/// The process number alone is not enough: processes in containers can have the same one.
pub fn new_dir(name: &str) -> PathBuf {
    let base = std::env::temp_dir();
    std::fs::create_dir_all(&base).unwrap();
    (0..)
        .map(|n| base.join(format!("{name}_{}_{n}", std::process::id())))
        .find(|dir| match std::fs::create_dir(dir) {
            Ok(()) => true,
            Err(error) if error.kind() == ErrorKind::AlreadyExists => false,
            Err(error) => panic!("{}: {error}", dir.display()),
        })
        .unwrap()
}

/// Like [`Command::output`], but fails the test if the process does not end within five minutes.
///
/// `mpirun` sometimes hangs after all of its ranks have ended, or cannot start any of them. It is
/// then started again, up to three times in all, with the files in `dir`, where the process writes,
/// as they were before.
/// A rank that still runs at the limit is a failure at once.
pub fn output(command: &mut Command, dir: &Path) -> Output {
    output_within(command, dir, LIMIT, QUIET)
}

/// [`output`] of a process that writes no files.
pub fn output_without_files(command: &mut Command) -> Output {
    let dir = new_dir("time_limit_no_files");
    let output = output(command, &dir);
    std::fs::remove_dir_all(dir).unwrap();
    output
}

/// All that a process wrote, normal output first.
///
/// For a job of `mpirun`, look for a message here and not in `stderr` alone. `eprintln!` writes a
/// line in several pieces, and Open MPI 5 can put a piece without its line break into the normal
/// output, if the same rank has just written there.
pub fn text(output: &Output) -> String {
    [&output.stdout, &output.stderr]
        .map(|bytes| String::from_utf8_lossy(bytes))
        .concat()
}

/// What `mpirun` of Open MPI says if it fails before it starts any rank.
const NOT_STARTED: &str = "The PMIx server's listener thread failed to start";

enum End {
    Exit(ExitStatus),
    /// `mpirun` ended with an error before it started any rank.
    NotStarted(ExitStatus),
    /// `mpirun` hangs although no rank runs any more.
    Mpirun,
    Limit,
}

/// Signs of a failure in the output of a rank or of `mpirun`.
const FAILURES: [&str; 4] = ["panicked", "FAILED", "MPI_ABORT", "exited on signal"];

/// [`output`] with the time `limit`, and with `quiet` as the time without a running rank after which
/// `mpirun` itself hangs.
pub fn output_within(
    command: &mut Command,
    dir: &Path,
    limit: Duration,
    quiet: Duration,
) -> Output {
    let is_mpirun = Path::new(command.get_program()).ends_with("mpirun");
    let before = is_mpirun.then(|| {
        let before = new_dir("time_limit_before");
        copy_files(dir, &before);
        before
    });
    let mut hung = Vec::new();
    let (end, id, output) = loop {
        let (end, id, output) = attempt(command, limit, quiet);
        let reason = match end {
            End::Mpirun => "hangs although all of its ranks have ended",
            End::NotStarted(_) => NOT_STARTED,
            _ => break (end, id, output),
        };
        let Some(before) = before.as_ref().filter(|_| hung.len() + 1 < STARTS) else {
            break (end, id, output);
        };
        // Not `eprintln!`, whose text `cargo test` hides if the test passes.
        let text = format!("RETRY: mpirun (process {id}): {reason}\n");
        let _ = std::io::stderr().write_all(text.as_bytes());
        std::fs::remove_dir_all(dir).unwrap();
        copy_files(before, dir);
        hung.push((id, output.map(text_of)));
    };
    // A failure that does not come back must not be lost with an earlier start.
    let passed = matches!(end, End::Exit(status) if status.success());
    for (id, [stdout, stderr]) in hung {
        assert!(
            !passed
                || !FAILURES
                    .iter()
                    .any(|sign| stdout.contains(sign) || stderr.contains(sign)),
            "process {id} failed, and passed when it was repeated: {command:?}\n{stdout}\n{stderr}"
        );
    }
    if let Some(before) = before {
        std::fs::remove_dir_all(before).unwrap();
    }
    let reason = match end {
        End::Exit(status) | End::NotStarted(status) => {
            return Output {
                status,
                stdout: output[0].clone(),
                stderr: output[1].clone(),
            }
        }
        End::Mpirun => format!(
            "is mpirun, which hung {STARTS} times in a row although all of its ranks had ended"
        ),
        End::Limit => format!("did not end within {limit:?}"),
    };
    let [stdout, stderr] = output.map(text_of);
    panic!("process {id} {reason}, and was killed: {command:?}\n{stdout}\n{stderr}");
}

fn text_of(bytes: Vec<u8>) -> String {
    String::from_utf8_lossy(&bytes).into_owned()
}

/// Copies everything in `from` to the folder `to`.
fn copy_files(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for entry in std::fs::read_dir(from).unwrap().flatten() {
        let (source, target) = (entry.path(), to.join(entry.file_name()));
        if source.is_dir() {
            copy_files(&source, &target);
        } else {
            std::fs::copy(source, target).unwrap();
        }
    }
}

/// How one start of `command` ended, its process, and its standard output and error.
fn attempt(command: &mut Command, limit: Duration, quiet: Duration) -> (End, u32, [Vec<u8>; 2]) {
    // Files, because a rank that is left could keep a pipe open.
    let dir = new_dir("time_limit");
    let paths = [dir.join("out"), dir.join("err")];
    let [out, err] = paths.clone().map(|path| File::create(path).unwrap());
    let mut child = command
        .stdin(Stdio::null())
        .stdout(out)
        .stderr(err)
        .spawn()
        .expect("start the child simulation");
    let is_mpirun = Path::new(command.get_program()).ends_with("mpirun");
    let end = wait(&mut child, limit, is_mpirun.then_some(quiet));
    if matches!(end, End::Mpirun | End::Limit) {
        // A working `mpirun` ends its ranks on SIGTERM; one that hangs needs SIGKILL.
        let _ = Command::new("kill").arg(child.id().to_string()).status();
        std::thread::sleep(Duration::from_secs(5));
        let _ = child.kill();
        child.wait().unwrap();
    }
    let text = paths.map(|path| std::fs::read(path).unwrap());
    let _ = std::fs::remove_dir_all(dir);
    let end = match end {
        End::Exit(status)
            if is_mpirun
                && !status.success()
                && String::from_utf8_lossy(&text[1]).contains(NOT_STARTED) =>
        {
            End::NotStarted(status)
        }
        end => end,
    };
    (end, child.id(), text)
}

fn wait(child: &mut Child, limit: Duration, quiet: Option<Duration>) -> End {
    let start = Instant::now();
    let (mut looked, mut active) = (start, start);
    loop {
        if let Some(status) = child.try_wait().unwrap() {
            return End::Exit(status);
        }
        if let Some(quiet) = quiet.filter(|&quiet| looked.elapsed() > quiet / 20) {
            looked = Instant::now();
            if has_running_child(child.id()) {
                active = looked;
            } else if active.elapsed() > quiet {
                return End::Mpirun;
            }
        }
        if start.elapsed() > limit {
            return End::Limit;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}

/// Whether a child of process `id` runs; ranks that have ended stay as zombies (`Z`).
fn has_running_child(id: u32) -> bool {
    let list = Command::new("ps")
        .args(["-A", "-o", "ppid=", "-o", "stat="])
        .output();
    let Ok(list) = list else {
        return true;
    };
    String::from_utf8_lossy(&list.stdout).lines().any(|line| {
        let mut words = line.split_whitespace();
        words.next() == Some(id.to_string().as_str()) && !words.any(|stat| stat.starts_with('Z'))
    })
}
