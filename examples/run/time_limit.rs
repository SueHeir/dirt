//! Runs a child process of a test with a time limit; included by tests that expect MPI errors.

use std::fs::File;
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

/// Much longer than any of these runs takes on a busy machine.
const LIMIT: Duration = Duration::from_secs(300);

/// Like [`Command::output`], but kills the process and fails the test after [`LIMIT`].
///
/// `mpirun` sometimes stays behind after all of its ranks have stopped with an error.
pub fn output(command: &mut Command) -> Output {
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    let call = CALLS.fetch_add(1, Ordering::Relaxed);
    // Files, because a rank that is left could keep a pipe open.
    let path = |stream: &str| {
        let name = format!("time_limit_{}_{call}_{stream}", std::process::id());
        std::env::temp_dir().join(name)
    };
    let paths = [path("out"), path("err")];
    let [out, err] = paths.clone().map(|path| File::create(path).unwrap());
    let mut child = command
        .stdin(Stdio::null())
        .stdout(out)
        .stderr(err)
        .spawn()
        .expect("start the child simulation");
    let start = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break Some(status);
        }
        if start.elapsed() > LIMIT {
            // A working `mpirun` ends its ranks on SIGTERM; one that hangs needs SIGKILL.
            let _ = Command::new("kill").arg(child.id().to_string()).status();
            std::thread::sleep(Duration::from_secs(5));
            let _ = child.kill();
            child.wait().unwrap();
            break None;
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    let [stdout, stderr] = paths.map(|path| {
        let text = std::fs::read(&path).unwrap();
        let _ = std::fs::remove_file(path);
        text
    });
    let Some(status) = status else {
        panic!(
            "process {} did not end within {LIMIT:?} and was killed: {command:?}\n{}\n{}",
            child.id(),
            String::from_utf8_lossy(&stdout),
            String::from_utf8_lossy(&stderr)
        );
    };
    Output {
        status,
        stdout,
        stderr,
    }
}
