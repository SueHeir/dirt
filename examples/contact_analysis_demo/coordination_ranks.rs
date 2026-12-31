//! Every contact counts for both of its particles, on any rank layout and across periodic faces.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_atom::DemAtom;
use dirt_core::dirt_contact_analysis::ContactAnalysis;
use dirt_core::prelude::*;
use std::fmt::Write;
use std::process::Command;

const CASE: &str = "COORDINATION_RANKS_CONFIG";
const OUTPUT: &str = "COORDINATION_RANKS_OUTPUT";
const SIZE: f64 = 0.02;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [1, 1, 4], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Positions and radii of a disordered packing with slight overlaps.
fn packing() -> Vec<([f64; 3], f64)> {
    let mut state = 20261231_u64;
    let mut random = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 40) as f64 / (1_u64 << 24) as f64
    };
    let spacing = SIZE / 7.0;
    (0..343)
        .map(|n| {
            let cell = [n % 7, n / 7 % 7, n / 49];
            let position = cell.map(|c| spacing * (c as f64 + 0.4 + 0.2 * random()));
            (position, 0.0013 + 0.0002 * random())
        })
        .collect()
}

/// Contacts of each particle, counted with nearest images.
fn expected(packing: &[([f64; 3], f64)], periodic: bool) -> Vec<f64> {
    let touch = |&(a, r): &([f64; 3], f64), &(b, s): &([f64; 3], f64)| {
        let distance = (0..3)
            .map(|d| (a[d] - b[d]).abs())
            .map(|x| if periodic { x.min(SIZE - x) } else { x })
            .map(|x| x * x)
            .sum::<f64>();
        distance < (r + s) * (r + s)
    };
    let contacts = |a| packing.iter().filter(|b| touch(a, b)).count() as f64 - 1.0;
    packing.iter().map(contacts).collect()
}

/// Result of the last step.
struct Measured {
    /// Position, radius and clump of each sphere, by tag.
    spheres: Vec<Vec<f64>>,
    /// Contacts of each sphere, by tag.
    counts: Vec<f64>,
    /// `coord_avg`, `rattler_fraction`, `contacts` and the number of rows in the contact files.
    totals: [f64; 4],
}

/// Runs `steps` steps with the spheres of `packing` or else with `clumps`.
fn run(
    packing: &[([f64; 3], f64)],
    clumps: &str,
    periodic: bool,
    newton: bool,
    layout: [usize; 3],
    steps: usize,
    dt: f64,
) -> Measured {
    let [x, y, z] = layout;
    let ranks = x * y * z;
    let name = format!(
        "coordination_{}_{x}{y}{z}_{periodic}_{newton}_{steps}",
        std::process::id()
    );
    let dir = std::env::temp_dir().join(name);
    std::fs::create_dir_all(&dir).unwrap();
    let mut spheres = "x,y,z,radius\n".to_string();
    for ([x, y, z], radius) in packing {
        writeln!(spheres, "{x},{y},{z},{radius}").unwrap();
    }
    let file = dir.join("spheres.csv");
    std::fs::write(&file, spheres).unwrap();
    let insert = format!(
        r#"
[[particles.insert]]
source = "file"
format = "csv"
file = "{}"
material = "glass"
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}
"#,
        file.display()
    );
    let insert = if clumps.is_empty() { &insert } else { clumps };
    let last = steps - 1;
    let boundary = if periodic { "periodic" } else { "fixed" };
    let config = format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_high = {SIZE}
y_high = {SIZE}
z_high = {SIZE}
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
bin_size = 0.004
newton = {newton}

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5

{insert}
[contact_analysis]
coordination = true
rattlers = true
fabric_tensor = true
interval = {interval}

[run]
dt = {dt:e}
steps = {steps}
thermo = {interval}
"#,
        interval = last.max(1),
    );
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
    let output = command
        .args(["--exact", "child", "--ignored", "--nocapture"])
        .env(CASE, config)
        .env(OUTPUT, &dir)
        .output()
        .expect("start the child simulation");
    assert!(
        output.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let mut spheres = std::collections::BTreeMap::new();
    let mut totals = [0.0; 4];
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap();
        for line in text.lines() {
            let mut row: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
            let tag = row.remove(0) as u32;
            assert!(spheres.insert(tag, row).is_none(), "tag {tag} twice");
        }
        let rows = dir.join(format!("contact/contact_{last:06}_rank{rank}.csv"));
        totals[3] += std::fs::read_to_string(rows).unwrap().lines().count() as f64 - 1.0;
    }
    let thermo = std::fs::read_to_string(dir.join("thermo")).unwrap();
    for (total, value) in totals.iter_mut().zip(thermo.split(' ')) {
        *total = value.parse().unwrap();
    }
    std::fs::remove_dir_all(dir).unwrap();
    let spheres: Vec<_> = spheres.into_values().collect();
    Measured {
        counts: spheres.iter().map(|row| row[5]).collect(),
        spheres,
        totals,
    }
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
        output_dir: std::env::var(OUTPUT).ok(),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(ClumpPlugin)
        .add_plugins(ContactAnalysisPlugin);
    let is_last = |step: &RunState, run: &RunConfig| {
        step.total_cycle + 1 == run.current_stage(0).steps as usize
    };
    // The positions of the analysis, before the end of the step moves the clumps.
    app.add_update_system(
        move |atoms: Res<Atom>,
              registry: Res<AtomDataRegistry>,
              comm: Res<CommResource>,
              step: Res<RunState>,
              run: Res<RunConfig>| {
            if !is_last(&step, &run) {
                return;
            }
            let dir = std::env::var(OUTPUT).unwrap();
            let analysis = registry.expect::<ContactAnalysis>("coordination test");
            let dem = registry.expect::<DemAtom>("coordination test");
            let rows: String = (0..atoms.nlocal() as usize)
                .map(|i| {
                    let ([x, y, z], tag) = (atoms.pos[i], atoms.tag[i]);
                    let (radius, body) = (dem.radius[i], dem.body_id[i]);
                    let count = analysis.coordination[i];
                    format!("{tag} {x:e} {y:e} {z:e} {radius:e} {body} {count}\n")
                })
                .collect();
            std::fs::write(format!("{dir}/{}", comm.rank()), rows).unwrap();
        },
        ParticleSimScheduleSet::PreFinalIntegration,
    );
    app.add_update_system(
        move |thermo: Res<Thermo>, comm: Res<CommResource>| {
            let dir = std::env::var(OUTPUT).unwrap();
            if comm.rank() == 0 && thermo.values.contains_key("contacts") {
                let totals = ["coord_avg", "rattler_fraction", "contacts"]
                    .map(|name| thermo.values[name].to_string());
                std::fs::write(format!("{dir}/thermo"), totals.join(" ")).unwrap();
            }
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

#[test]
fn every_contact_counts_for_both_particles() {
    let packing = packing();
    let mut failures = String::new();
    for periodic in [false, true] {
        let expected = expected(&packing, periodic);
        let particles = packing.len() as f64;
        let contacts = expected.iter().sum::<f64>() / 2.0;
        let rattlers = expected.iter().filter(|&&count| count < 4.0).count() as f64;
        for newton in [true, false] {
            for &layout in LAYOUTS {
                let Measured { counts, totals, .. } =
                    run(&packing, "", periodic, newton, layout, 1, 1.0e-12);
                let wrong = counts.iter().zip(&expected).filter(|(a, b)| a != b).count();
                let right = [
                    2.0 * contacts / particles,
                    rattlers / particles,
                    contacts,
                    contacts,
                ];
                if wrong > 0 || totals != right {
                    writeln!(
                        failures,
                        "{layout:?}, periodic {periodic}, newton {newton}: {wrong} particles \
                         wrong; average, rattlers, contacts, rows {totals:?}, not {right:?}"
                    )
                    .unwrap();
                }
            }
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}

/// Contacts between different clumps, for each sphere, from what the child wrote.
fn contacts_between_clumps(spheres: &[Vec<f64>]) -> Vec<f64> {
    let touch = |a: &[f64], b: &[f64]| {
        let distance = (0..3).map(|d| {
            let gap = (a[d] - b[d]).abs();
            gap.min(SIZE - gap).powi(2)
        });
        a[4] != b[4] && distance.sum::<f64>() < (a[3] + b[3]).powi(2)
    };
    let contacts = |a| spheres.iter().filter(|b| touch(a, b)).count() as f64;
    spheres.iter().map(|a| contacts(a)).collect()
}

#[test]
fn spheres_of_one_clump_are_not_in_contact() {
    let clumps = r#"
[[clump.definitions]]
name = "trimer"
spheres = [{ offset = [-0.0008, 0.0, 0.0], radius = 0.001 }, { offset = [0.0, 0.0004, 0.0], radius = 0.0011 }, { offset = [0.0008, 0.0, 0.0], radius = 0.001 }]

[[clump.insert]]
definition = "trimer"
count = 80
density = 2500.0
material = "glass"
velocity = 3.0
random_orientation = true
seed = 5
"#;
    let mut failures = String::new();
    for newton in [true, false] {
        for &layout in LAYOUTS {
            let measured = run(&[], clumps, true, newton, layout, 300, 1.0e-5);
            let expected = contacts_between_clumps(&measured.spheres);
            let particles = expected.len() as f64;
            let contacts = expected.iter().sum::<f64>() / 2.0;
            assert!(
                particles == 240.0 && contacts > 20.0,
                "{contacts} contacts of {particles}"
            );
            let rattlers = expected.iter().filter(|&&count| count < 4.0).count() as f64;
            let right = [
                2.0 * contacts / particles,
                rattlers / particles,
                contacts,
                contacts,
            ];
            if measured.counts != expected || measured.totals != right {
                let what = "average, rattlers, contacts, rows";
                let totals = measured.totals;
                writeln!(
                    failures,
                    "{layout:?}, newton {newton}: {what} {totals:?}, not {right:?}"
                )
                .unwrap();
            }
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}
