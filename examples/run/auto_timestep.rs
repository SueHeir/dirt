//! Without `dt`, the timestep must respect every stiffness and radius that the input gives.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const CASE: &str = "AUTO_TIMESTEP_CONFIG";
const OUTPUT: &str = "AUTO_TIMESTEP_OUTPUT";
/// Lets the child add the bond plugin before the one that sets the timestep.
const BONDS_EARLY: &str = "AUTO_TIMESTEP_BONDS_EARLY";
/// Rayleigh time of a sphere of radius 1 m of the test material, in seconds.
const RAYLEIGH: f64 = std::f64::consts::PI / 0.91738 / 40.0;

/// What is left at the end of a run.
#[derive(Debug)]
struct End {
    dt: f64,
    particles: usize,
    /// Largest speed (m/s).
    speed: f64,
    text: String,
}

/// Runs `time` seconds in a periodic box of `size`, on `ranks` ranks along x.
fn run(ranks: usize, size: f64, time: f64, dem: &str, material: &str, rest: &str) -> End {
    run_in(None, ranks, size, time, dem, material, rest)
}

/// The same with the checkpoints in the folder `restart`.
fn run_in(
    restart: Option<&Path>,
    ranks: usize,
    size: f64,
    time: f64,
    dem: &str,
    material: &str,
    rest: &str,
) -> End {
    let config = format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1

[domain]
x_high = {size}
y_high = {size}
z_high = {size}

[neighbor]
bin_size = {bin}

[dem]
{dem}

[[dem.materials]]
name = "soft"
youngs_mod = 1.0e7
poisson_ratio = 0.25
{material}
{rest}
"#,
        bin = size / 8.0,
    );
    execute(restart, ranks, time, &config)
}

/// Runs `config` for `time` in a new process for each rank.
fn execute(restart: Option<&Path>, ranks: usize, time: f64, config: &str) -> End {
    execute_in_order(restart, ranks, time, config, false)
}

fn execute_in_order(
    restart: Option<&Path>,
    ranks: usize,
    time: f64,
    config: &str,
    bonds_early: bool,
) -> End {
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
    static RUNS: AtomicUsize = AtomicUsize::new(0);
    let run = RUNS.fetch_add(1, Ordering::Relaxed);
    let name = format!("auto_timestep_{}_{run}", std::process::id());
    let dir = restart.map_or_else(|| std::env::temp_dir().join(name), PathBuf::from);
    std::fs::create_dir_all(&dir).unwrap();
    let output = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(OUTPUT, &dir)
        .env("AUTO_TIMESTEP_TIME", time.to_string())
        .envs(bonds_early.then_some((BONDS_EARLY, "1")))
        .output()
        .expect("start the child simulation");
    let text = String::from_utf8_lossy(&output.stdout).into_owned()
        + &String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{text}");
    let mut end = End {
        dt: 0.0,
        particles: 0,
        speed: 0.0,
        text,
    };
    for rank in 0..ranks {
        let row = std::fs::read_to_string(dir.join(format!("end_{rank}"))).unwrap();
        let row: Vec<f64> = row.split(' ').map(|x| x.parse().unwrap()).collect();
        end.dt = row[0];
        end.particles += row[1] as usize;
        end.speed = end.speed.max(row[2]);
    }
    if restart.is_none() {
        std::fs::remove_dir_all(&dir).unwrap();
    }
    end
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(config) = std::env::var(CASE) else {
        return;
    };
    let mut app = App::new();
    let config = format!("{config}\n[[run]]\nsteps = 100000000\n");
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: std::env::var(OUTPUT).ok(),
    });
    app.add_plugins(CorePlugins);
    if std::env::var(BONDS_EARLY).is_ok() {
        app.add_plugins(DemAtomPlugin)
            .add_plugins(DemBondPlugin)
            .add_plugins(DemAtomInsertPlugin)
            .add_plugins(VelocityVerletPlugin::new())
            .add_plugins(HertzMindlinContactPlugin)
            .add_plugins(RotationalDynamicsPlugin);
    } else {
        app.add_plugins(GranularDefaultPlugins)
            .add_plugins(DemBondPlugin);
    }
    app.add_plugins(ClumpPlugin).add_plugins(FixesPlugin);
    app.add_update_system(
        |atoms: Res<Atom>,
         comm: Res<CommResource>,
         mut steps: Local<usize>,
         mut manager: ResMut<SchedulerManager>| {
            *steps += 1;
            let time: f64 = std::env::var("AUTO_TIMESTEP_TIME")
                .unwrap()
                .parse()
                .unwrap();
            if *steps as f64 * atoms.dt < time {
                return;
            }
            let speeds = atoms.vel[..atoms.nlocal() as usize]
                .iter()
                .map(|v| v.iter().map(|&x| (x as f64).powi(2)).sum::<f64>().sqrt());
            let row = format!(
                "{:e} {} {:e}",
                atoms.dt,
                speeds.len(),
                speeds.fold(0.0, f64::max)
            );
            let dir = std::env::var(OUTPUT).unwrap();
            std::fs::write(format!("{dir}/end_{}", comm.rank()), row).unwrap();
            manager.advance_requested = true;
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// One sphere at `(x, middle, middle)` that moves at `speed` along x.
fn sphere(radius: f64, x: f64, middle: f64, speed: f64) -> String {
    let e = 1.0e-9;
    format!(
        r#"
[[particles.insert]]
material = "soft"
count = 1
radius = {radius}
density = 2500.0
velocity_x = {speed:?}
region = {{ type = "block", min = [{x}, {middle}, {middle}], max = [{}, {}, {}] }}
"#,
        x + e,
        middle + e,
        middle + e
    )
}

const PLAIN: &str = "restitution = 0.5\nfriction = 0.3";
#[cfg(feature = "mpi_backend")]
const RANKS: &[usize] = &[1, 2, 4];
#[cfg(not(feature = "mpi_backend"))]
const RANKS: &[usize] = &[1];

#[test]
fn soft_large_spheres_get_the_full_rayleigh_step() {
    for &ranks in RANKS {
        let end = run(ranks, 0.8, 1.0e-3, "", PLAIN, &sphere(0.05, 0.1, 0.4, 0.0));
        let expected = 0.15 * RAYLEIGH * 0.05;
        assert!((end.dt / expected - 1.0).abs() < 1.0e-12, "{end:?}");
    }
}

#[test]
fn stiff_bonds_limit_the_step() {
    let radius = 0.005;
    for &ranks in RANKS {
        let chain: String = (0..8)
            .map(|n| {
                let speed = 0.01 * [1.0, -1.0][n % 2];
                sphere(radius, 0.02 + 0.01 * n as f64, 0.06, speed)
            })
            .collect();
        for bonds in [
            "youngs_modulus = 1.0e8\nshear_modulus = 4.0e7",
            "normal_stiffness = 1.0e3\nbending_stiffness = 1.0e2",
            "normal_stiffness = 1.0e3\nnormal_damping = 1.0e2",
        ] {
            let bonds =
                format!("{chain}\n[bonds]\nauto_bond = true\nbond_tolerance = 1.01\n{bonds}");
            let end = run(ranks, 0.12, 0.05, "", PLAIN, &bonds);
            assert!(
                end.particles == 8 && end.speed < 0.05,
                "{ranks} ranks: {end:?}"
            );
            assert!(end.text.contains("limited by bonds"), "{end:?}");
        }
    }
}

#[test]
fn hooke_stiffness_limits_the_step() {
    let hooke = "contact_model = \"hooke\"";
    let material = "restitution = 0.9\nkn = 1.0e6\nkt = 1.0e6";
    for &ranks in RANKS {
        let pair = sphere(0.005, 0.04, 0.05, 0.5) + &sphere(0.005, 0.0502, 0.05, -0.5);
        let end = run(ranks, 0.1, 5.0e-3, hooke, material, &pair);
        let rebound = end.speed / 0.5;
        assert!(
            (rebound - 0.9).abs() < 0.02,
            "{ranks} ranks: {rebound}: {end:?}"
        );
        assert!(
            end.text.contains("limited by Hooke contact stiffness"),
            "{end:?}"
        );
    }
}

#[test]
fn rolling_and_twisting_stiffness_limit_the_step() {
    for (model, stiffness) in [
        (
            "rolling_model = \"sds\"",
            "rolling_friction = 0.1\nrolling_stiffness = 100.0",
        ),
        (
            "twisting_model = \"sds\"",
            "twisting_friction = 0.1\ntwisting_stiffness = 100.0",
        ),
    ] {
        let material = format!("{PLAIN}\n{stiffness}");
        let end = run(
            1,
            0.1,
            1.0e-5,
            model,
            &material,
            &sphere(0.005, 0.05, 0.05, 0.0),
        );
        // A pair of springs of 100 N m/rad between two spheres.
        let inertia: f64 = 0.4 * 2500.0 * 4.0 / 3.0 * std::f64::consts::PI * 0.005_f64.powi(5);
        assert!(end.dt < 0.5 / (200.0 / inertia).sqrt(), "{model}: {end:?}");
    }
}

#[test]
fn small_particles_inserted_later_limit_the_step() {
    let rate = |radius: &str| {
        format!(
            r#"{}
[[particles.insert]]
material = "soft"
radius = {radius}
density = 2500.0
velocity = 0.5
rate = 20
rate_interval = 40
rate_limit = 100
region = {{ type = "block", min = [0.02, 0.002, 0.002], max = [0.038, 0.038, 0.038] }}
"#,
            sphere(0.005, 0.008, 0.02, 0.0)
        )
    };
    for &ranks in RANKS {
        let end = run(ranks, 0.04, 0.03, "", PLAIN, &rate("0.0005"));
        assert!(
            (end.dt / (0.15 * RAYLEIGH * 0.0005) - 1.0).abs() < 1.0e-12,
            "{end:?}"
        );
        assert!(
            end.particles == 101 && end.speed < 3.0,
            "{ranks} ranks: {end:?}"
        );
    }
    let uniform = r#"{ distribution = "uniform", min = 0.0005, max = 0.001 }"#;
    let end = run(1, 0.04, 1.0e-4, "", PLAIN, &rate(uniform));
    assert!(
        (end.dt / (0.15 * RAYLEIGH * 0.0005) - 1.0).abs() < 1.0e-12,
        "{end:?}"
    );
    let wide = r#"{ distribution = "gaussian", mean = 0.001, std = 0.0004 }"#;
    let end = run(1, 0.04, 1.0e-4, "", PLAIN, &rate(wide));
    assert!(
        end.text.contains("cannot cover its smallest particles"),
        "{end:?}"
    );
}

#[test]
fn a_run_without_known_particles_says_so() {
    let end = run(1, 0.04, 1.0e-3, "", PLAIN, "");
    assert_eq!(end.dt, 0.15e-3);
    assert!(end.text.contains("no particle is known"), "{end:?}");
}

#[test]
fn a_resumed_run_does_not_take_longer_steps_than_its_checkpoint() {
    let dir = std::env::temp_dir().join(format!("auto_timestep_{}", std::process::id()));
    let sphere = sphere(0.05, 0.1, 0.4, 0.0);
    let written = format!("{sphere}\n[restart]\ninterval = 1\n");
    let (hooke, stiff) = ("contact_model = \"hooke\"", "restitution = 0.5\nkn = 1.0e8");
    let first = run_in(Some(&dir), 1, 0.8, 1.0e-3, hooke, stiff, &written);
    assert!(first.dt < 0.1 * 0.15 * RAYLEIGH * 0.05, "{first:?}");
    let resumed = format!("{sphere}\n[restart]\nread = true\n");
    let end = run_in(Some(&dir), 1, 0.8, 1.0e-3, "", PLAIN, &resumed);
    assert_eq!(end.dt, first.dt, "{end:?}");
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_step_above_one_unit_of_time_is_not_taken_for_a_checkpoint() {
    let end = run(
        1,
        8.0e4,
        1.0e3,
        "",
        PLAIN,
        &sphere(5.0e3, 1.0e4, 4.0e4, 0.0),
    );
    let expected = 0.15 * RAYLEIGH * 5.0e3;
    assert!((end.dt / expected - 1.0).abs() < 1.0e-12, "{end:?}");
    assert!(!end.text.contains("checkpoint"), "{end:?}");
}

#[test]
fn small_particles_that_fall_on_a_floor_later_stay_in_an_open_box() {
    let config = format!(
        r#"
[domain]
x_high = 1.0
y_high = 1.0
z_high = 4.0
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
bin_size = 0.12

[gravity]
gz = -9.81

[[dem.materials]]
name = "soft"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.5
friction = 0.5

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "soft"
{}
[[particles.insert]]
material = "soft"
rate = 20
rate_interval = 200
rate_limit = 100
radius = 0.005
density = 2500.0
region = {{ type = "block", min = [0.1, 0.1, 0.1], max = [0.9, 0.9, 0.5] }}
"#,
        sphere(0.05, 0.5, 0.06, 0.0)
    );
    let end = execute(None, 1, 0.6, &config);
    // A fall from the top of the region ends at 3.1 m/s.
    assert!(end.particles == 101 && end.speed < 3.2, "{end:?}");
}

#[test]
fn bonds_limit_the_step_in_any_plugin_order_and_every_stage() {
    let chain: String = (0..8)
        .map(|n| {
            let speed = 0.01 * [1.0, -1.0][n % 2];
            sphere(0.05, 0.2 + 0.1 * n as f64, 0.6, speed)
        })
        .collect();
    let config = |first_stage: &str| {
        format!(
            r#"
[domain]
x_high = 1.2
y_high = 1.2
z_high = 1.2

[neighbor]
bin_size = 0.12

[[dem.materials]]
name = "soft"
youngs_mod = 1.0e7
poisson_ratio = 0.25
{PLAIN}
{chain}
[bonds]
auto_bond = true
bond_tolerance = 1.01
youngs_modulus = 1.0e8
shear_modulus = 4.0e7
{first_stage}
"#
        )
    };
    let usual = execute(None, 1, 0.2, &config(""));
    for first_stage in [
        "",
        "[[run]]\nsteps = 3\n",
        "[[run]]\nsteps = 3\ndt = 1.0e-6\n",
    ] {
        let end = execute_in_order(None, 1, 0.2, &config(first_stage), true);
        assert_eq!(end.dt, usual.dt, "{first_stage}: {end:?}");
        assert!(end.particles == 8 && end.speed < 0.05, "{end:?}");
    }
}

#[test]
fn viscous_damping_limits_the_step() {
    let viscous = "\n[[viscous]]\ngroup = \"all\"\ngamma = 5000.0\n";
    let resting = sphere(0.05, 0.4, 0.4, 0.5) + viscous;
    for &ranks in RANKS {
        let end = run(ranks, 0.8, 0.1, "", PLAIN, &resting);
        assert!(end.particles == 1 && end.speed < 0.5, "{ranks}: {end:?}");
        assert!(end.text.contains("limited by viscous damping"), "{end:?}");
    }
    // The small particles that a rate block adds later are damped as well.
    let later = r#"
[[particles.insert]]
material = "soft"
radius = 0.005
density = 2500.0
velocity = 0.5
rate = 5
rate_interval = 20
rate_limit = 20
region = { type = "block", min = [0.02, 0.02, 0.02], max = [0.78, 0.3, 0.78] }
"#;
    let viscous = viscous.replace("5000.0", "50.0");
    let end = run(
        1,
        0.8,
        0.05,
        "",
        PLAIN,
        &(sphere(0.05, 0.4, 0.4, 0.0) + later + &viscous),
    );
    assert!(end.particles == 21 && end.speed < 1.0, "{end:?}");
    assert!(end.text.contains("limited by viscous damping"), "{end:?}");
}

#[test]
fn a_deep_overlap_is_reported_once() {
    for contact in ["", "contact_model = \"hooke\""] {
        let pair = sphere(0.05, 0.3, 0.4, 10.0) + &sphere(0.05, 0.42, 0.4, -10.0);
        let end = run(
            1,
            0.8,
            0.01,
            contact,
            "restitution = 0.9\nkn = 1.0e6",
            &pair,
        );
        let reports = end
            .text
            .matches("pairs are closer than 0.9 contact distances");
        assert_eq!(reports.count(), 1, "{end:?}");
    }
    let end = run(1, 0.8, 0.01, "", PLAIN, &sphere(0.05, 0.3, 0.4, 10.0));
    assert!(!end.text.contains("contact distances"), "{end:?}");
}
