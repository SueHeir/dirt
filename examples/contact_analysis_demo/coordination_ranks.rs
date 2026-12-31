//! Every contact counts for both of its particles, on any rank layout and across periodic faces.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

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

/// Contacts of each particle, and `coord_avg`, `rattler_fraction`, `contacts` and the number of
/// rows in the contact files.
fn measured(
    packing: &[([f64; 3], f64)],
    periodic: bool,
    newton: bool,
    layout: [usize; 3],
) -> (Vec<f64>, [f64; 4]) {
    let [x, y, z] = layout;
    let ranks = x * y * z;
    let name = format!(
        "coordination_{}_{x}{y}{z}_{periodic}_{newton}",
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

[[particles.insert]]
source = "file"
format = "csv"
file = "{}"
material = "glass"
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[contact_analysis]
coordination = true
rattlers = true
fabric_tensor = true
interval = 1

[run]
dt = 1.0e-12
steps = 1
thermo = 1
"#,
        file.display()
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
    let mut counts = vec![f64::NAN; packing.len()];
    let mut totals = [0.0; 4];
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap();
        for line in text.lines() {
            let (tag, count) = line.split_once(' ').unwrap();
            counts[tag.parse::<usize>().unwrap()] = count.parse().unwrap();
        }
        let rows = dir.join(format!("contact/contact_000000_rank{rank}.csv"));
        totals[3] += std::fs::read_to_string(rows).unwrap().lines().count() as f64 - 1.0;
    }
    let thermo = std::fs::read_to_string(dir.join("thermo")).unwrap();
    for (total, value) in totals.iter_mut().zip(thermo.split(' ')) {
        *total = value.parse().unwrap();
    }
    std::fs::remove_dir_all(dir).unwrap();
    (counts, totals)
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
        .add_plugins(ContactAnalysisPlugin);
    app.add_update_system(
        |atoms: Res<Atom>,
         registry: Res<AtomDataRegistry>,
         thermo: Res<Thermo>,
         comm: Res<CommResource>| {
            let dir = std::env::var(OUTPUT).unwrap();
            let analysis = registry.expect::<ContactAnalysis>("coordination test");
            let rows: String = (0..atoms.nlocal() as usize)
                .map(|i| format!("{} {}\n", atoms.tag[i], analysis.coordination[i]))
                .collect();
            std::fs::write(format!("{dir}/{}", comm.rank()), rows).unwrap();
            if comm.rank() == 0 {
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
                let (counts, totals) = measured(&packing, periodic, newton, layout);
                let wrong = counts.iter().zip(&expected).filter(|(a, b)| a != b).count();
                let rows = if newton { contacts } else { totals[3] };
                let right = [
                    2.0 * contacts / particles,
                    rattlers / particles,
                    contacts,
                    rows,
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
