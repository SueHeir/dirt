//! Group fixes must handle particles that rate insertion adds between two mask rebuilds.
//!
//! MPI allows calls from one thread only, so this file has a single `#[test]`.

use dirt_core::prelude::*;
use soil_core::{CommunicationPlugin, DomainPlugin, GroupPlugin, NeighborPlugin, RunPlugin};

const STEPS: usize = 12;
const DT: f64 = 1.0e-6;
/// Velocity of every inserted particle.
const INSERTED: f64 = -0.25;

/// Inserts one particle every four steps, all of them in the group `grains`.
fn app(fixes: &str) -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
[domain]
x_high = 0.02
y_high = 0.02
z_high = 0.02

[neighbor]
bin_size = 0.004

[[dem.materials]]
name = "glass"
youngs_mod = 7.0e7
poisson_ratio = 0.25
restitution = 0.9

[[particles.insert]]
material = "glass"
radius = 0.001
density = 2500.0
velocity_z = {INSERTED:?}
region = {{ type = "block", min = [0.002, 0.002, 0.002], max = [0.018, 0.018, 0.018] }}
rate = 1
rate_interval = 4
seed = 3

[[group]]
name = "grains"
type = [0]

{fixes}

[run]
steps = {STEPS}
dt = {DT:?}
"#
    )));
    app.add_resource(Input {
        filename: "insertion.toml".to_string(),
        output_dir: None,
    });
    app.add_plugins(CommunicationPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(DemAtomPlugin)
        .add_plugins(DemAtomInsertPlugin)
        .add_plugins(VelocityVerletPlugin::new())
        .add_plugins(FixesPlugin);
    app.prepare();
    app
}

/// Runs every step and returns the z velocity of each particle at each step, indexed by tag.
fn z_velocities(fixes: &str) -> Vec<Vec<f64>> {
    let mut app = app(fixes);
    let trace: Vec<Vec<f64>> = (0..STEPS)
        .map(|_| {
            app.run();
            let atoms = app.get_resource_ref::<Atom>().unwrap();
            let nlocal = atoms.nlocal() as usize;
            let mut by_tag: Vec<_> = (0..nlocal)
                .map(|i| (atoms.tag[i], atoms.vel[i][2]))
                .collect();
            by_tag.sort_by_key(|(tag, _)| *tag);
            by_tag.into_iter().map(|(_, vz)| vz as f64).collect()
        })
        .collect();
    assert!(
        trace[STEPS - 1].len() >= 3,
        "particles must be inserted during the run"
    );
    trace
}

/// Checks each particle in its first step and in all later steps.
fn assert_velocities(trace: &[Vec<f64>], first: f64, later: f64) {
    let mut known = 0;
    for (step, row) in trace.iter().enumerate() {
        for (tag, &vz) in row.iter().enumerate() {
            let expected = if tag < known { later } else { first };
            let tolerance = f64::max(1.0e-12, 8.0 * Real::EPSILON as f64 * expected.abs());
            assert!(
                (vz - expected).abs() < tolerance,
                "step {step}, tag {tag}: {vz}"
            );
        }
        known = row.len();
    }
}

fn move_linear_takes_over_from_the_second_step() {
    let trace = z_velocities("[[move_linear]]\ngroup = \"grains\"\nvz = 0.5\n");
    assert_velocities(&trace, INSERTED, 0.5);
}

fn freeze_holds_inserted_particles() {
    let trace = z_velocities("[[freeze]]\ngroup = \"grains\"\n");
    assert_velocities(&trace, 0.0, 0.0);
}

fn every_group_fix_runs_while_particles_are_inserted() {
    let trace = z_velocities(
        r#"
[[addforce]]
group = "grains"
fz = 1.0e-3

[[setforce]]
group = "grains"
fz = 0.0

[[viscous]]
group = "grains"
gamma = 0.0

[[cundall]]
group = "grains"
gamma_l = 0.5
gamma_a = 0.5

[[nve_limit]]
group = "grains"
max_displacement = 1.0e-7
"#,
    );
    let limited = -1.0e-7 / DT;
    assert_velocities(&trace, limited, limited);
}

#[test]
fn group_fixes_accept_inserted_particles() {
    move_linear_takes_over_from_the_second_step();
    freeze_holds_inserted_particles();
    every_group_fix_runs_while_particles_are_inserted();
}
