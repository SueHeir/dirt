//! A clump must stay with its spheres when it lies next to a face or a border between ranks.
//!
//! The spheres are sent by SOIL and the body by `dirt_clump`, so both must choose the same rank.
//! Every case runs in its own process, because MPI allows calls from one thread only.
#![cfg(feature = "mpi_backend")]

use dirt_core::dirt_clump::insert_clump;
use dirt_core::prelude::*;
use std::process::Command;

#[path = "../run/time_limit.rs"]
mod time_limit;

const CASE: &str = "CLUMP_BORDERS_CASE";
const OUTPUT: &str = "CLUMP_BORDERS_OUTPUT";
const STEPS: usize = 400;
const DT: f64 = 1.0e-4;
const GRAVITY: f64 = -10.0;

/// Distances to a face or border that single precision does or does not resolve.
const GAPS: [f64; 7] = [-1.0e-7, -1.0e-9, -1.0e-18, 0.0, 1.0e-18, 1.0e-9, 1.0e-7];

/// Ends of the parts of the box along x; one of them can be wider than half the box.
fn ends(case: &str, ranks: usize) -> Vec<f64> {
    match (case, ranks) {
        ("wide", 3) => vec![0.0, 0.7, 0.85, 1.0],
        ("wide", 4) => vec![0.0, 0.1, 0.8, 0.9, 1.0],
        _ => (0..=ranks).map(|n| n as f64 / ranks as f64).collect(),
    }
}

/// Places a clump at every gap next to every end, and lets them cross it with a small speed.
fn place(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut bodies: ResMut<MultisphereBodyStore>,
    definitions: Res<ClumpRegistry>,
    mut domain: ResMut<Domain>,
    comm: Res<CommResource>,
) {
    let case = std::env::var(CASE).unwrap();
    let (rank, ranks) = (comm.rank() as usize, comm.size() as usize);
    let ends = ends(&case, ranks);
    domain.sub_domain_low[0] = ends[rank];
    domain.sub_domain_high[0] = ends[rank + 1];
    domain.update_derived();
    let mut id = 0;
    for &end in &ends[1..] {
        for (n, gap) in GAPS.into_iter().enumerate() {
            for (m, speed) in [0.0, 1.0e-7, -1.0e-7, 0.5, -0.5].into_iter().enumerate() {
                id += 1;
                let x = end + gap;
                let inside = x - f64::floor(x);
                // One rank stores it, also if the sum has rounded to the end of the box.
                let owner = (0..ranks).rfind(|&r| inside >= ends[r]).unwrap();
                if owner != rank {
                    continue;
                }
                let com = [x, 0.07 + 0.14 * n as f64, 0.1 + 0.2 * m as f64];
                let def = &definitions.defs[0];
                let atoms = &mut *atoms;
                insert_clump(
                    atoms,
                    &registry,
                    &mut bodies,
                    def,
                    com,
                    [speed, 0.0, 0.0],
                    2500.0,
                    0,
                    id,
                );
            }
        }
    }
}

/// Counts the bodies whose spheres are not all on this rank, and compares the fall at the end.
fn watch(
    atoms: Res<Atom>,
    bodies: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    comm: Res<CommResource>,
    mut state: Local<(usize, f64)>,
) {
    let local = particles.with(|clump| {
        let ids = clump.body_id[..atoms.nlocal() as usize].iter();
        ids.map(|&id| id as u32).collect::<Vec<_>>()
    });
    let complete = |id: u32| local.iter().filter(|&&other| other == id).count() == 2;
    let split = bodies
        .bodies
        .iter()
        .filter(|body| !complete(body.id))
        .count();
    state.0 += 1;
    state.1 += comm.all_reduce_sum_f64(split as f64);
    if state.0 == STEPS {
        let speed = GRAVITY * DT * STEPS as f64;
        let wrong = |body: &&MultisphereBody| (body.com_vel[2] - speed).abs() > 1.0e-3;
        let wrong = bodies.bodies.iter().filter(wrong).count() as f64;
        let count = bodies.bodies.len() as f64;
        let [wrong, count] = [wrong, count].map(|n| comm.all_reduce_sum_f64(n));
        if comm.rank() == 0 {
            let file = format!("{}/result", std::env::var(OUTPUT).unwrap());
            std::fs::write(file, format!("{} {wrong} {count}", state.1)).unwrap();
        }
    }
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(_) = std::env::var(CASE) else {
        return;
    };
    let ranks = std::env::var("CLUMP_BORDERS_RANKS").unwrap();
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1

[domain]
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "periodic"

[neighbor]
bin_size = 0.05

[gravity]
gz = {GRAVITY:?}

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5

[[clump.definitions]]
name = "pair"
spheres = [{{ offset = [-0.002, 0.0, 0.0], radius = 0.002 }}, {{ offset = [0.002, 0.0, 0.0], radius = 0.002 }}]

[[run]]
dt = {DT:?}
steps = {STEPS}
thermo = 1000
"#
    )));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: std::env::var(OUTPUT).ok(),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(ClumpPlugin);
    app.add_setup_system(
        place.after(soil_core::DOMAIN_READ_INPUT),
        ScheduleSetupSet::Setup,
    );
    app.add_update_system(
        watch.after(dirt_core::dirt_clump::update_clump_positions),
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

fn check(case: &str, all_ranks: &[usize]) {
    for &ranks in all_ranks {
        let dir = time_limit::new_dir("clump_borders");
        let mut command = Command::new("mpirun");
        command
            .args(["--oversubscribe", "-n", &ranks.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, case)
            .env("CLUMP_BORDERS_RANKS", ranks.to_string())
            .env(OUTPUT, &dir);
        let output = time_limit::output(&mut command, &dir);
        let text = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{case}, {ranks} ranks: {text}");
        let result = std::fs::read_to_string(dir.join("result")).unwrap();
        let clumps = ranks * GAPS.len() * 5;
        assert_eq!(
            result,
            format!("0 0 {clumps}"),
            "{case}, {ranks} ranks: body steps without all spheres, bodies with a wrong fall, bodies"
        );
        std::fs::remove_dir_all(dir).unwrap();
    }
}

#[test]
fn clumps_at_equal_parts_keep_their_spheres() {
    check("equal", &[1, 2, 3, 4]);
}

#[test]
fn clumps_at_a_part_wider_than_half_the_box_keep_their_spheres() {
    check("wide", &[3, 4]);
}
