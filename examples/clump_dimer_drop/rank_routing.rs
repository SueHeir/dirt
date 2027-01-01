//! A clump must stay with its spheres on every way from rank to rank: along all axes, through
//! faces and borders at once, in tilted and fixed boxes, and while the load is balanced.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.
#![cfg(feature = "mpi_backend")]

use dirt_core::dirt_clump::insert_clump;
use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::collections::{HashMap, HashSet};
use std::process::Command;

const CASE: &str = "CLUMP_ROUTING_CASE";
const OUTPUT: &str = "CLUMP_ROUTING_OUTPUT";
const CLUMPS: u32 = 400;
const STEPS: usize = 800;
const DT: f64 = 1.0e-4;
const GRAVITY: f64 = -10.0;
/// Distances to a face or border that single precision does or does not resolve.
const GAPS: [f64; 9] = [-1e-7, -1e-9, -1e-16, -1e-18, 0.0, 1e-18, 1e-16, 1e-9, 1e-7];
const SPEEDS: [f64; 7] = [0.0, 1e-7, -1e-7, 0.5, -0.5, 5.0, -5.0];

#[derive(Clone, Copy, Debug)]
struct Case {
    grid: [usize; 3],
    /// Whether one rank holds more than half of the box along an axis with three or four ranks.
    wide: bool,
    tilt: [f64; 3],
    fixed: bool,
    /// Steps between two changes of the borders; 0 for none.
    balance: usize,
}

const PLAIN: Case = Case {
    grid: [1, 1, 1],
    wide: false,
    tilt: [0.0; 3],
    fixed: false,
    balance: 0,
};
const TILT: [f64; 3] = [0.3, 0.1, -0.2];

const CASES: &[Case] = &[
    PLAIN,
    Case {
        grid: [2, 1, 1],
        ..PLAIN
    },
    Case {
        grid: [1, 1, 3],
        ..PLAIN
    },
    Case {
        grid: [3, 1, 1],
        wide: true,
        ..PLAIN
    },
    Case {
        grid: [1, 3, 1],
        wide: true,
        ..PLAIN
    },
    Case {
        grid: [1, 1, 4],
        wide: true,
        ..PLAIN
    },
    Case {
        grid: [2, 2, 1],
        ..PLAIN
    },
    Case {
        grid: [3, 2, 1],
        wide: true,
        ..PLAIN
    },
    Case {
        grid: [2, 2, 1],
        tilt: TILT,
        ..PLAIN
    },
    Case {
        grid: [3, 1, 1],
        wide: true,
        tilt: TILT,
        ..PLAIN
    },
    Case {
        grid: [1, 4, 1],
        wide: true,
        tilt: TILT,
        ..PLAIN
    },
    Case {
        grid: [3, 1, 1],
        wide: true,
        fixed: true,
        ..PLAIN
    },
    Case {
        grid: [2, 2, 1],
        fixed: true,
        ..PLAIN
    },
    Case {
        grid: [3, 1, 1],
        balance: 20,
        ..PLAIN
    },
    Case {
        grid: [4, 1, 1],
        balance: 20,
        ..PLAIN
    },
];

/// Ends of the parts of the box along an axis with `n` ranks.
fn ends(n: usize, wide: bool) -> Vec<f64> {
    match (wide, n) {
        (true, 3) => vec![0.0, 0.7, 0.85, 1.0],
        (true, 4) => vec![0.0, 0.1, 0.8, 0.9, 1.0],
        _ => (0..=n).map(|k| k as f64 / n as f64).collect(),
    }
}

fn case() -> Case {
    CASES[std::env::var(CASE).unwrap().parse::<usize>().unwrap()]
}

/// Divides the box and places clumps, about half of their coordinates next to a face or border.
fn place(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut bodies: ResMut<MultisphereBodyStore>,
    definitions: Res<ClumpRegistry>,
    mut domain: ResMut<Domain>,
    comm: Res<CommResource>,
) {
    let case = case();
    let rank = comm.processor_position().map(|r| r as usize);
    let ends = case.grid.map(|n| ends(n, case.wide));
    for d in 0..3 {
        let [low, high] = [ends[d][rank[d]], ends[d][rank[d] + 1]];
        (domain.sub_domain_low[d], domain.sub_domain_high[d]) = (low, high);
        (domain.sub_lamda_low[d], domain.sub_lamda_high[d]) = (low, high);
    }
    domain.triclinic = case.tilt != [0.0; 3];
    domain.tilt = case.tilt;
    domain.update_derived();
    let mut state = 12345_u64;
    let mut pick = |n: usize| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize % n
    };
    for id in 1..=CLUMPS {
        let (mut lamda, mut vel) = ([0.0; 3], [0.0; 3]);
        let anywhere = pick(3);
        for d in 0..3 {
            let ends = &ends[d];
            lamda[d] = if d != anywhere && pick(3) > 0 {
                ends[pick(ends.len())] + GAPS[pick(GAPS.len())]
            } else {
                (pick(1_000_000) as f64 + 0.5) / 1e6
            };
            if case.fixed {
                lamda[d] = lamda[d].clamp(0.001, 0.999);
            }
            if case.balance > 0 && d == 0 {
                // Equal numbers in unequal parts, so that the first rank gets more than half.
                let parts: &[f64] = if case.grid[0] == 3 {
                    &[0.0, 0.55, 0.78, 1.0]
                } else {
                    &[0.0, 0.55, 0.7, 0.85, 1.0]
                };
                let k = id as usize % case.grid[0];
                let inside = (pick(1_000_000) as f64 + 0.5) / 1e6;
                lamda[d] = parts[k] + (parts[k + 1] - parts[k]) * inside;
            }
            vel[d] = SPEEDS[pick(SPEEDS.len())] * if case.balance > 0 { 0.2 } else { 1.0 };
        }
        vel[2] = 0.0;
        let owner = |d: usize| {
            let inside = lamda[d] - lamda[d].floor();
            (0..case.grid[d]).rfind(|&r| inside >= ends[d][r]).unwrap()
        };
        if (0..3).all(|d| owner(d) == rank[d]) {
            let com = if domain.triclinic {
                domain.lamda2x(lamda)
            } else {
                lamda
            };
            let (atoms, def) = (&mut *atoms, &definitions.defs[0]);
            insert_clump(atoms, &registry, &mut bodies, def, com, vel, 2500.0, 0, id);
        }
    }
}

/// What a rank has seen so far.
#[derive(Default)]
struct Seen {
    steps: usize,
    split: usize,
    arrived: usize,
    before: HashSet<u32>,
    wide: usize,
}

fn watch(
    atoms: Res<Atom>,
    bodies: Res<MultisphereBodyStore>,
    domain: Res<Domain>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    comm: Res<CommResource>,
    mut seen: Local<Seen>,
) {
    let mut spheres: HashMap<u32, usize> = HashMap::new();
    particles.with(|clump| {
        for &id in &clump.body_id[..atoms.nlocal() as usize] {
            *spheres.entry(id as u32).or_default() += 1;
        }
    });
    let here: HashSet<u32> = bodies.bodies.iter().map(|body| body.id).collect();
    seen.split += here.iter().filter(|id| spheres.get(id) != Some(&2)).count();
    seen.split += spheres.keys().filter(|id| !here.contains(id)).count();
    if seen.steps > 0 {
        seen.arrived += here.difference(&seen.before).count();
    }
    seen.before = here;
    seen.steps += 1;
    let part = domain.sub_domain_high[0] - domain.sub_domain_low[0];
    seen.wide += usize::from(part > 0.5 * domain.size[0]);
    if seen.steps == STEPS {
        let speed = GRAVITY * DT * STEPS as f64;
        let wrong = |body: &&MultisphereBody| (body.com_vel[2] - speed).abs() > 1.0e-3;
        let wrong = bodies.bodies.iter().filter(wrong).count();
        let result = [
            seen.split,
            wrong,
            bodies.bodies.len(),
            seen.arrived,
            seen.wide,
        ];
        let result = result.map(|n| comm.all_reduce_sum_f64(n as f64).to_string());
        if comm.rank() == 0 {
            let file = format!("{}/result", std::env::var(OUTPUT).unwrap());
            std::fs::write(file, result.join(" ")).unwrap();
        }
    }
}

#[test]
#[ignore = "started as a child process by the other test"]
fn child() {
    if std::env::var(CASE).is_err() {
        return;
    }
    let case = case();
    let [x, y, z] = case.grid;
    let boundary = if case.fixed { "fixed" } else { "periodic" };
    let mut app = App::new();
    // The clumps are so small and soft that they do not disturb each other's fall.
    app.add_resource(Config::from_str(&format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "periodic"

[neighbor]
bin_size = 0.05

[gravity]
gz = {GRAVITY:?}

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e-20
poisson_ratio = 0.3
restitution = 0.5

[[clump.definitions]]
name = "pair"
spheres = [{{ offset = [-2.0e-5, 0.0, 0.0], radius = 2.0e-5 }}, {{ offset = [2.0e-5, 0.0, 0.0], radius = 2.0e-5 }}]

[[run]]
dt = {DT:?}
steps = {STEPS}
thermo = 1000
"#
    )));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(ClumpPlugin);
    if case.balance > 0 {
        app.add_plugins(soil_core::LoadBalancePlugin {
            every: case.balance,
            nbins: 64,
        });
    }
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

#[test]
fn clumps_keep_their_spheres_on_every_way() {
    for (n, case) in CASES.iter().enumerate() {
        let ranks: usize = case.grid.iter().product();
        let dir = time_limit::new_dir("clump_routing");
        let mut command = Command::new("mpirun");
        command
            .args(["--oversubscribe", "-n", &ranks.to_string()])
            .arg(std::env::current_exe().unwrap())
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, n.to_string())
            .env(OUTPUT, &dir);
        let output = time_limit::output(&mut command, &dir);
        let text = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{case:?}: {text}");
        let result = std::fs::read_to_string(dir.join("result")).unwrap();
        std::fs::remove_dir_all(dir).unwrap();
        let result: Vec<usize> = result.split(' ').map(|n| n.parse().unwrap()).collect();
        let [split, wrong, bodies, arrived, wide] = result[..] else {
            panic!("{result:?}");
        };
        assert_eq!((split, wrong), (0, 0), "{case:?}: split, wrong fall");
        if case.fixed {
            assert!(bodies > 200, "{case:?}: {bodies} bodies");
        } else {
            assert_eq!(bodies, CLUMPS as usize, "{case:?}");
        }
        // The case must really do what it is meant to test.
        assert!(ranks == 1 || arrived > 20, "{case:?}: {arrived} arrived");
        assert!(case.balance == 0 || wide > 100, "{case:?}: {wide} wide");
    }
}
