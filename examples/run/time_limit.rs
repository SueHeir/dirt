//! Runs a child process of a test with a time limit; included by tests that expect MPI errors.

use std::fs::File;
use std::io::Write;
use std::process::{Child, Command, ExitStatus, Output, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

/// Much longer than any of these runs takes on a busy machine.
const LIMIT: Duration = Duration::from_secs(300);
/// Time without a running rank after which `mpirun` itself hangs.
const QUIET: Duration = Duration::from_secs(60);

/// Like [`Command::output`], but fails the test if the process does not end within [`LIMIT`].
///
/// `mpirun` sometimes hangs after all of its ranks have ended. It is then started once more. A
/// rank that still runs at the limit is a failure at once.
pub fn output(command: &mut Command) -> Output {
    output_within(command, LIMIT, QUIET)
}

enum End {
    Exit(ExitStatus),
    /// `mpirun` hangs although no rank runs any more.
    Mpirun,
    Limit,
}

pub fn output_within(command: &mut Command, limit: Duration, quiet: Duration) -> Output {
    let (end, id, first) = attempt(command, limit, quiet);
    let (end, id, output) = if let End::Mpirun = end {
        // Not `eprintln!`, whose text `cargo test` hides if the test passes.
        let text =
            format!("RETRY: mpirun (process {id}) hangs although all of its ranks have ended\n");
        let _ = std::io::stderr().write_all(text.as_bytes());
        attempt(command, limit, quiet)
    } else {
        (end, id, first)
    };
    let reason = match end {
        End::Exit(status) => {
            return Output {
                status,
                stdout: output[0].clone(),
                stderr: output[1].clone(),
            }
        }
        End::Mpirun => {
            "is mpirun, which hangs twice in a row although all of its ranks have ended".to_string()
        }
        End::Limit => format!("did not end within {limit:?}"),
    };
    let [stdout, stderr] = output.map(|text| String::from_utf8_lossy(&text).into_owned());
    panic!("process {id} {reason}, and was killed: {command:?}\n{stdout}\n{stderr}");
}

/// How one start of `command` ended, its process, and its standard output and error.
fn attempt(command: &mut Command, limit: Duration, quiet: Duration) -> (End, u32, [Vec<u8>; 2]) {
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
    let is_mpirun = std::path::Path::new(command.get_program()).ends_with("mpirun");
    let end = wait(&mut child, limit, is_mpirun.then_some(quiet));
    if !matches!(end, End::Exit(_)) {
        // A working `mpirun` ends its ranks on SIGTERM; one that hangs needs SIGKILL.
        let _ = Command::new("kill").arg(child.id().to_string()).status();
        std::thread::sleep(Duration::from_secs(5));
        let _ = child.kill();
        child.wait().unwrap();
    }
    let text = paths.map(|path| {
        let text = std::fs::read(&path).unwrap();
        let _ = std::fs::remove_file(path);
        text
    });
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
