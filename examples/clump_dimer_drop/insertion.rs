//! Clumps inserted at the start must not overlap across periodic faces, on any rank layout.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_atom::DemAtom;
use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

#[path = "../run/time_limit.rs"]
mod time_limit;

const CASE: &str = "CLUMP_INSERTION_CONFIG";
const OUTPUT: &str = "CLUMP_INSERTION_OUTPUT";
const BOX: f64 = 0.03;
/// Bounding radius of the rod.
const REACH: f64 = 0.0022;

#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1], [2, 1, 1], [2, 2, 1], [1, 1, 4]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[[1, 1, 1]];

/// Position, radius and clump (0 for a single sphere) of each sphere by tag.
type Spheres = BTreeMap<u32, [f64; 5]>;

/// Rods of three spheres with their centres anywhere between `margin` and the faces.
fn rods(count: usize, margin: f64, random_orientation: bool) -> String {
    let high = BOX - margin;
    format!(
        r#"
[[clump.insert]]
definition = "rod"
count = {count}
density = 2500.0
material = "glass"
random_orientation = {random_orientation}
seed = 11
region = {{ type = "block", min = [{margin}, {margin}, {margin}], max = [{high}, {high}, {high}] }}
"#
    )
}

const SPHERES: &str = r#"
[[particles.insert]]
material = "glass"
count = 150
radius = 0.0012
density = 2500.0
region = { type = "block", min = [0.0, 0.0, 0.0], max = [0.03, 0.03, 0.03] }
"#;

fn start(inserts: &str, boundary: &str, grid: [usize; 3]) -> Spheres {
    let (output, spheres) = try_start(inserts, boundary, grid);
    let text = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{text}");
    spheres
}

/// Starts a run; there are no spheres if it stops early.
fn try_start(inserts: &str, boundary: &str, [x, y, z]: [usize; 3]) -> (Output, Spheres) {
    let config = format!(
        r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_high = {BOX}
y_high = {BOX}
z_high = {BOX}
boundary_x = "{boundary}"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
bin_size = 0.003

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e6
poisson_ratio = 0.3
restitution = 0.5

[[clump.definitions]]
name = "rod"
spheres = [{{ offset = [-0.0012, 0.0, 0.0], radius = 0.001 }}, {{ offset = [0.0, 0.0, 0.0], radius = 0.001 }}, {{ offset = [0.0012, 0.0, 0.0], radius = 0.001 }}]
{inserts}
[run]
dt = 1.0e-12
steps = 1
"#
    );
    let ranks = x * y * z;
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
    let name = format!("clump_insertion_{}_{run}", std::process::id());
    let dir = std::env::temp_dir().join(name);
    std::fs::create_dir_all(&dir).unwrap();
    let output = time_limit::output(
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, config)
            .env(OUTPUT, &dir),
    );
    let mut spheres = Spheres::new();
    for rank in 0..ranks {
        let text = std::fs::read_to_string(dir.join(rank.to_string())).unwrap_or_default();
        for line in text.lines() {
            let row: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
            let sphere = row[1..].try_into().unwrap();
            assert!(spheres.insert(row[0] as u32, sphere).is_none());
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
    (output, spheres)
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
        .add_plugins(ClumpPlugin);
    app.add_update_system(
        |atoms: Res<Atom>, registry: Res<AtomDataRegistry>, comm: Res<CommResource>| {
            let dem = registry.expect::<DemAtom>("clump insertion test");
            let rows: String = (0..atoms.nlocal() as usize)
                .map(|i| {
                    let ([x, y, z], tag) = (atoms.pos[i], atoms.tag[i]);
                    let (radius, body) = (dem.radius[i], dem.body_id[i]);
                    format!("{tag} {x:e} {y:e} {z:e} {radius:e} {body}\n")
                })
                .collect();
            let dir = std::env::var(OUTPUT).unwrap();
            std::fs::write(format!("{dir}/{}", comm.rank()), rows).unwrap();
        },
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// Pairs of different bodies that overlap through nearest images, and the closest distance of
/// all such pairs over their contact distance.
fn overlaps(spheres: &Spheres) -> (usize, f64) {
    let rows: Vec<_> = spheres.values().collect();
    let (mut count, mut closest) = (0, f64::INFINITY);
    for (n, a) in rows.iter().enumerate() {
        for b in rows[..n].iter().filter(|b| a[4] == 0.0 || a[4] != b[4]) {
            let gap = (0..3).map(|d| a[d] - b[d]);
            let gap = gap.map(|x| x - BOX * (x / BOX).round());
            let distance = gap.map(|x| x * x).sum::<f64>().sqrt() / (a[3] + b[3]);
            closest = closest.min(distance);
            count += usize::from(distance < 1.0 - 1.0e-6);
        }
    }
    (count, closest)
}

#[test]
fn clumps_do_not_overlap_across_periodic_faces() {
    let mut failures = String::new();
    for (name, inserts, count) in [
        ("aligned rods", rods(150, 0.0, false), 450),
        ("random rods", rods(150, 0.0, true), 450),
        (
            "two blocks",
            rods(80, 0.0, true) + &rods(60, 0.0, false),
            420,
        ),
        (
            "rods between spheres",
            SPHERES.to_string() + &rods(80, 0.0, true),
            390,
        ),
    ] {
        let serial = start(&inserts, "periodic", [1, 1, 1]);
        for &grid in LAYOUTS {
            let spheres = start(&inserts, "periodic", grid);
            assert_eq!(spheres.len(), count, "{name}, {grid:?}");
            assert!(spheres == serial, "{name}: {grid:?} differs from one rank");
            let (pairs, closest) = overlaps(&spheres);
            if pairs > 0 {
                failures += &format!("{name}, {grid:?}: {pairs} pairs, closest {closest:.3}\n");
            }
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}

#[test]
fn clumps_away_from_the_faces_start_as_in_a_fixed_box() {
    for random in [false, true] {
        let inserts = rods(100, REACH, random);
        let fixed = start(&inserts, "fixed", [1, 1, 1]);
        assert_eq!(fixed.len(), 300);
        assert_eq!(start(&inserts, "periodic", [1, 1, 1]), fixed);
    }
}

#[test]
fn a_clump_that_meets_its_own_image_stops_the_run() {
    // Two spheres of radius 1 mm at `end` and its opposite, in a box of 30 mm.
    let pair = |end: [f64; 3], random: bool| {
        let [x, y, z] = end;
        format!(
            r#"
[[clump.definitions]]
name = "pair"
spheres = [{{ offset = [{x:?}, {y:?}, {z:?}], radius = 0.001 }}, {{ offset = [{:?}, {:?}, {:?}], radius = 0.001 }}]

[[clump.insert]]
definition = "pair"
count = 1
density = 2500.0
material = "glass"
random_orientation = {random}
region = {{ type = "block", min = [0.014, 0.014, 0.014], max = [0.016, 0.016, 0.016] }}
"#,
            -x, -y, -z
        )
    };
    // 28.2 mm apart, so 1.8 mm from the image; 27.8 mm apart leaves a gap of 0.2 mm.
    let (long, short) = (0.0141, 0.0139);
    for &grid in LAYOUTS {
        for (inserts, boundary, stops) in [
            (pair([long, 0.0, 0.0], false), "periodic", true),
            (pair([0.0, 0.0, long], false), "periodic", true),
            (pair([0.0144, 0.0144, 0.0], false), "periodic", true),
            (pair([0.0, long, 0.0], true), "periodic", true),
            (pair([short, 0.0, 0.0], false), "periodic", false),
            (pair([0.0, short, 0.0], true), "periodic", false),
            // Longer than the box, but its spheres pass beside their images.
            (pair([long, 0.002, 0.0], false), "periodic", false),
            (pair([0.0139, 0.0, 0.0], false), "fixed", false),
        ] {
            let (output, spheres) = try_start(&inserts, boundary, grid);
            let text = String::from_utf8_lossy(&output.stderr);
            assert_eq!(
                output.status.success(),
                !stops,
                "{grid:?}: {inserts}\n{text}"
            );
            assert_eq!(spheres.len(), if stops { 0 } else { 2 });
            if stops {
                let advice = if inserts.contains("random_orientation = true") {
                    "clump 'pair' could overlap itself|or set `random_orientation = false`"
                } else {
                    "clump 'pair' would overlap itself|turn the clump along a longer axis"
                };
                assert!(advice.split('|').all(|part| text.contains(part)), "{text}");
            }
        }
    }
}
