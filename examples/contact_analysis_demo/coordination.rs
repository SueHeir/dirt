//! The smallest coordination number must not depend on ranks that hold no particle.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::process::Command;

const CASE: &str = "COORDINATION_CONFIG";

/// `coord_min` after the last step for two spheres pressed together on the first rank.
fn coord_min(ranks: usize, speed: f64) -> f64 {
    let sphere = |x: f64| {
        let max = x + 1.0e-12;
        format!(
            r#"
[[particles.insert]]
material = "glass"
count = 1
radius = 0.001
density = 2500.0
velocity_x = {speed:?}
region = {{ type = "block", min = [{x}, 0.01, 0.01], max = [{max}, 0.010000001, 0.010000001] }}
"#
        )
    };
    let config = format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1

[domain]
x_high = 0.02
y_high = 0.02
z_high = 0.02
boundary_x = "fixed"

[neighbor]
bin_size = 0.004

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5
{}{}
[contact_analysis]
coordination = true

[[run]]
dt = 1.0e-6
steps = 20
thermo = 1
"#,
        sphere(0.0015),
        sphere(0.003499)
    );
    let exe = std::env::current_exe().expect("test executable path");
    let mut command = Command::new(if ranks == 1 {
        exe.as_os_str()
    } else {
        "mpirun".as_ref()
    });
    if ranks > 1 {
        command
            .args(["--oversubscribe", "-n", &ranks.to_string()])
            .arg(&exe);
    }
    let command = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config);
    let output = time_limit::output_without_files(command);
    let text = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success(),
        "{text}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let last = text
        .lines()
        .filter_map(|line| line.split_once("COORD_MIN "))
        .next_back();
    last.expect("the child reports").1.parse().unwrap()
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
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(ContactAnalysisPlugin);
    app.add_update_system(
        |thermo: Res<Thermo>, comm: Res<CommResource>| {
            if comm.rank() == 0 {
                println!("\nCOORD_MIN {}", thermo.values["coord_min"]);
            }
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

#[test]
fn a_rank_without_particles_does_not_set_the_minimum() {
    let ranks: &[usize] = if cfg!(feature = "mpi_backend") {
        &[1, 2, 4]
    } else {
        &[1]
    };
    for &ranks in ranks {
        assert_eq!(coord_min(ranks, 0.0), 1.0, "{ranks} ranks");
        // Both spheres leave the box at once.
        assert_eq!(coord_min(ranks, -1.0e4), 0.0, "{ranks} ranks, empty box");
    }
}
