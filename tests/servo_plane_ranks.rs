#![cfg(feature = "mpi_backend")]

use dirt_core::prelude::*;
use soil_core::{
    finalize_mpi, CommunicationPlugin, DomainPlugin, GroupPlugin, NeighborPlugin, RunPlugin,
};
use std::process::Command;

const CHILD: &str = "DIRT_SERVO_PLANE_CHILD";

fn simulate(size: &str) {
    // Both spheres are in the left half, but in different quarters.
    let config = format!(
        r#"
[comm]
processors_x = {size}
processors_y = 1
processors_z = 1

[domain]
x_high = 0.04
y_high = 0.04
z_high = 0.04
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
bin_size = 0.003

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.95

[[particles.insert]]
material = "glass"
count = 1
radius = 0.001
density = 2500.0
seed = 11
region = {{ type = "block", min = [0.004, 0.01, 0.0091], max = [0.006, 0.02, 0.0092] }}

[[particles.insert]]
material = "glass"
count = 1
radius = 0.001
density = 2500.0
seed = 12
region = {{ type = "block", min = [0.014, 0.01, 0.0091], max = [0.016, 0.02, 0.0092] }}

[[wall]]
material = "glass"
point_z = 0.01
normal_z = -1.0
servo = {{ target_force = 0.01, gain = 1.0, max_velocity = 1.0 }}

[run]
dt = 1.0e-6
steps = 10
"#
    );
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CommunicationPlugin);
    println!(
        "rank-test size={}",
        app.get_resource_ref::<CommResource>().unwrap().size()
    );
    app.add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(WallPlugin);
    app.prepare();
    for _ in 0..10 {
        app.run();
    }
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    if atoms.nlocal() == 0 {
        println!("empty rank");
    }
    let walls = app.get_resource_ref::<Walls>().unwrap();
    let lid = &walls.planes[0];
    println!("lid {} {}", lid.velocity[2], lid.point_z);
}

fn run(size: usize) -> Vec<[f64; 2]> {
    let output = Command::new("mpirun")
        .args([
            "--timeout",
            "60",
            "--oversubscribe",
            "-np",
            &size.to_string(),
        ])
        .arg(std::env::current_exe().unwrap())
        .arg("--nocapture")
        .env(CHILD, size.to_string())
        .output()
        .expect("launch mpirun");
    let stdout = String::from_utf8(output.stdout).unwrap();
    print!("{stdout}");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        stdout.lines().filter(|line| *line == "empty rank").count(),
        size / 2
    );
    let mut states = Vec::new();
    let mut reported = 0;
    for line in stdout.lines() {
        if let Some(n) = line.strip_prefix("rank-test size=") {
            assert_eq!(n.parse::<usize>().unwrap(), size);
            reported += 1;
        }
        if let Some(row) = line.strip_prefix("lid ") {
            let (v, z) = row.split_once(' ').unwrap();
            states.push([v.parse().unwrap(), z.parse().unwrap()]);
        }
    }
    assert_eq!(reported, size);
    assert_eq!(states.len(), size);
    states
}

#[test]
fn servo_plane_sums_contacts_across_ranks() {
    if let Ok(size) = std::env::var(CHILD) {
        simulate(&size);
        finalize_mpi();
        return;
    }
    let reference = run(1)[0];
    assert!(reference[0] > 0.0, "contact load must exceed the target");
    for states in [run(2), run(4)] {
        for state in &states {
            assert_eq!(
                state.map(f64::to_bits),
                states[0].map(f64::to_bits),
                "{states:?}"
            );
            for (value, expected) in state.iter().zip(reference) {
                assert!((value - expected).abs() <= 1e-12, "{value} != {expected}");
            }
        }
    }
}
