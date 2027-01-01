//! Rigid clumps must start a Lees–Edwards shear on the same velocity profile as spheres.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_atom::DemAtom;
use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::Command;

const CASE: &str = "CLUMP_SHEAR_CONFIG";
const OUTPUT: &str = "CLUMP_SHEAR_OUTPUT";
/// Box from -0.5 to 1.5 in every direction.
const CENTER: f64 = 0.5;
const SIZE: f64 = 2.0;
const PARTICLES: usize = 60;
/// Clumps next to the upper y face, some of them across it.
const AT_FACE: usize = 10;
const TOLERANCE: f64 = if cfg!(feature = "precision-double") {
    1e-12
} else {
    1e-5
};

/// Position and velocity of a sphere, or of the center of mass of a clump, and its spin.
#[derive(Clone, Copy)]
struct Particle {
    pos: [f64; 3],
    vel: [f64; 3],
    omega: [f64; 3],
    /// Largest distance in y of its spheres from the center of the box.
    reach: f64,
}

/// The spheres and the clumps, by tag and body id.
type State = [BTreeMap<u32, Particle>; 2];

struct Case {
    dir: PathBuf,
    /// Speed of the particles before the shear.
    speed: f64,
}

const SHEAR: &str = "deform = { xy = { style = \"erate\", rate = 0.8 } }\n";

fn stage(name: &str, steps: usize, more: &str) -> String {
    format!("[[run]]\nname = \"{name}\"\nsteps = {steps}\ndt = 1.0e-3\nthermo = 1000\n{more}")
}

impl Case {
    fn new(name: &str, speed: f64) -> Self {
        let dir = std::env::temp_dir().join(format!("clump_shear_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Case { dir, speed }
    }

    /// State at the end of the run.
    fn run(&self, restart: &str, stages: &[String]) -> State {
        let config = format!(
            r#"
{restart}
[domain]
x_low = -0.5
x_high = 1.5
y_low = -0.5
y_high = 1.5
z_low = -0.5
z_high = 1.5
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "periodic"

[neighbor]
skin_fraction = 1.2
bin_size = 0.1

[gravity]
gz = 0.0

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e5
poisson_ratio = 0.3
restitution = 0.5
friction = 0.5

[[particles.insert]]
material = "glass"
count = {PARTICLES}
radius = 0.004
density = 2500.0
{velocity}

[[clump.definitions]]
name = "dimer"
spheres = [{{ offset = [-0.04, 0.0, 0.0], radius = 0.004 }}, {{ offset = [0.04, 0.0, 0.0], radius = 0.004 }}]

[[clump.insert]]
definition = "dimer"
count = {free}
density = 2500.0
material = "glass"
random_orientation = true
seed = 5
{velocity}

[[clump.insert]]
definition = "dimer"
count = {AT_FACE}
density = 2500.0
material = "glass"
random_orientation = true
seed = 6
region = {{ type = "block", min = [-0.5, 1.48, -0.5], max = [1.5, 1.5, 1.5] }}
{velocity}

{stages}"#,
            velocity = if self.speed > 0.0 {
                format!("velocity = {}", self.speed)
            } else {
                String::new()
            },
            free = PARTICLES - AT_FACE,
            stages = stages.join("\n"),
        );
        let output = Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, &config)
            .env(OUTPUT, &self.dir)
            .output()
            .expect("start the child simulation");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut state = State::default();
        for line in std::fs::read_to_string(self.dir.join("state"))
            .unwrap()
            .lines()
        {
            let v: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
            let part = |i: usize| [v[i], v[i + 1], v[i + 2]];
            let particle = Particle {
                pos: part(2),
                vel: part(5),
                omega: part(8),
                reach: v[11],
            };
            state[v[0] as usize].insert(v[1] as u32, particle);
        }
        let spheres = PARTICLES + if config.contains("chains.csv") { 16 } else { 0 };
        assert_eq!(state.each_ref().map(BTreeMap::len), [spheres, PARTICLES]);
        state
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn write_state(
    atoms: Res<Atom>,
    bodies: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, (Read<ClumpAtom>, Read<DemAtom>)>,
) {
    let mut rows = Vec::new();
    let mut add = |kind: u8, id: u32, values: [[f64; 3]; 3], reach: f64| {
        let values: Vec<String> = values.iter().flatten().map(|x| format!("{x:e}")).collect();
        rows.push(format!("{kind} {id} {} {reach:e}", values.join(" ")));
    };
    let mut reaches = BTreeMap::<u32, f64>::new();
    #[allow(clippy::unnecessary_cast)]
    particles.with(|(clump, dem)| {
        for i in 0..atoms.nlocal() as usize {
            let [pos, vel] = [atoms.pos[i], atoms.vel[i]].map(|v| v.map(|x| x as f64));
            let reach = (pos[1] - CENTER).abs();
            if clump.body_id[i] == 0.0 {
                add(0, atoms.tag[i], [pos, vel, dem.omega[i]], reach);
            } else {
                let largest = reaches.entry(clump.body_id[i] as u32).or_default();
                *largest = largest.max(reach);
            }
        }
    });
    for body in &bodies.bodies {
        let state = [body.com_pos, body.com_vel, body.omega];
        add(1, body.id, state, reaches[&body.id]);
    }
    let dir = std::env::var(OUTPUT).unwrap();
    std::fs::write(format!("{dir}/state"), rows.join("\n")).unwrap();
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
        .add_plugins(GravityPlugin)
        .add_plugins(DeformPlugin)
        .add_plugins(DemBondPlugin)
        .add_plugins(FixesPlugin)
        .add_plugins(SoilFixesPlugin)
        .add_plugins(ClumpPlugin);
    app.add_update_system(
        write_state.after(dirt_core::dirt_clump::update_clump_positions),
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.start();
}

/// Every particle that was at rest must move on the profile of `rate`, without spin.
fn assert_on_profile(state: &State, rate: f64) {
    for (particles, kind) in state.iter().zip(["sphere", "clump"]) {
        for (id, p) in particles {
            let expected = [rate * (p.pos[1] - CENTER), 0.0, 0.0];
            for d in 0..3 {
                assert!(
                    (p.vel[d] - expected[d]).abs() < TOLERANCE,
                    "{kind} {id} at y = {}: velocity {:?}, expected {expected:?}",
                    p.pos[1],
                    p.vel
                );
            }
            assert_eq!(p.omega, [0.0; 3], "{kind} {id} spins");
        }
    }
}

#[test]
fn clumps_start_on_the_profile_of_the_flow() {
    let case = Case::new("start", 0.0);
    let state = case.run("", &[stage("settle", 5, ""), stage("shear", 5, SHEAR)]);
    assert_on_profile(&state, 0.8);
    let across = state[1].values().filter(|p| p.reach > SIZE / 2.0);
    assert!(across.count() > 2, "no clump lies across the y face");
}

#[test]
fn a_later_shear_stage_adds_only_the_difference() {
    let case = Case::new("stages", 0.0);
    let slower = SHEAR.replace("0.8", "0.3");
    let stages = [
        stage("first", 5, SHEAR),
        stage("same", 5, SHEAR),
        stage("pause", 5, ""),
        stage("again", 5, SHEAR),
    ];
    assert_on_profile(&case.run("", &stages), 0.8);
    let slow = [&stages[..], &[stage("slower", 5, &slower)]].concat();
    assert_on_profile(&case.run("", &slow), 0.3);
}

#[test]
fn a_shear_that_starts_after_a_restart_gives_the_profile() {
    let case = Case::new("restart", 0.0);
    case.run("", &[stage("settle", 5, "save_at_end = true\n")]);
    let resumed = case.run("[restart]\nread = true", &[stage("shear", 5, SHEAR)]);
    assert_on_profile(&resumed, 0.8);
}

/// Four chains of four bonded spheres along y, one of them across the y face.
///
/// They hit nothing: a collision makes rounding errors grow too fast for a comparison.
fn chains(dir: &std::path::Path) -> String {
    let mut rows = "x,y,z,radius\n".to_string();
    for (x, y) in [(-0.3, -0.2), (0.1, 0.4), (0.5, 0.9), (1.31, 1.47)] {
        for k in 0..4 {
            let y = y + 0.018 * f64::from(k);
            let y = if y < 1.5 { y } else { y - SIZE };
            rows += &format!("{x},{y},0.61,0.01\n");
        }
    }
    let file = dir.join("chains.csv");
    std::fs::write(&file, rows).unwrap();
    format!(
        r#"
[bonds]
auto_bond = true
bond_tolerance = 1.05
youngs_modulus = 1.0e5
shear_modulus = 4.0e4

[[particles.insert]]
source = "file"
format = "csv"
file = "{}"
material = "glass"
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}
"#,
        file.display()
    )
}

#[test]
fn a_run_resumed_twice_during_a_shear_continues() {
    // Rounding errors of the soft chains grow quickly, so the run is short.
    let steps = 100;
    for format in ["bincode", "json"] {
        let case = Case::new(format, 0.0);
        let chains = chains(&case.dir);
        let part =
            |restart: &str| format!("{chains}\n[restart]\nformat = \"{format}\"\n{restart}\n");
        let whole = case.run(&part(""), &[stage("shear", 3 * steps, SHEAR)]);
        let interval = part(&format!("interval = {}", steps - 1));
        case.run(&interval, &[stage("shear", steps, SHEAR)]);
        let again = part(&format!("read = true\ninterval = {}", 2 * steps - 1));
        case.run(&again, &[stage("shear", steps, SHEAR)]);
        let resumed = case.run(&part("read = true"), &[stage("shear", steps, SHEAR)]);
        let tilt = 0.8 * 1.0e-3 * 3.0 * steps as f64 * SIZE;
        for (kind, (resumed, whole)) in resumed.iter().zip(&whole).enumerate() {
            assert_eq!(resumed.len(), whole.len());
            for (id, a) in resumed {
                let b = whole[id];
                // Both runs may show different periodic images.
                let mut moved = [0, 1, 2].map(|d| a.pos[d] - b.pos[d]);
                let rows = (moved[1] / SIZE).round();
                moved[0] -= rows * tilt;
                let faster = a.vel[0] - b.vel[0] - rows * 0.8 * SIZE;
                for x in moved {
                    let off = x - SIZE * (x / SIZE).round();
                    assert!(off.abs() < 100.0 * TOLERANCE, "{format} {kind} {id}: {off}");
                }
                assert!(
                    faster.abs() < 100.0 * TOLERANCE,
                    "{format} {kind} {id}: {faster}"
                );
            }
        }
    }
}

#[test]
fn clumps_follow_a_changing_box_from_the_first_step() {
    // Length of y after 30 steps, over the length at the start.
    for (style, scale) in [
        ("style = \"erate\", rate = -2.0", 1.0 - 0.06),
        ("style = \"vel\", velocity = -4.0", 1.0 - 0.06),
        ("style = \"final\", lo = -0.4, hi = 1.3", 0.85),
    ] {
        let case = Case::new("size", 0.0);
        let start = case.run("", &[stage("rest", 1, "")]);
        let deform = format!("deform = {{ y = {{ {style} }} }}\n");
        let squeeze = |steps: usize| [stage("squeeze", steps, &deform)];
        let whole = case.run("", &squeeze(30));
        // The checkpoints are written after 10 and 20 steps, in the middle of the stage.
        case.run("[restart]\ninterval = 9", &squeeze(30)[..]);
        keep_checkpoint(&case, 9);
        case.run("[restart]\nread = true\ninterval = 19", &squeeze(20));
        keep_checkpoint(&case, 19);
        let resumed = case.run("[restart]\nread = true", &squeeze(10));
        let center = if scale == 0.85 { 0.45 } else { CENTER };
        for (kind, start) in start.iter().enumerate() {
            for (id, p) in start {
                let expected = center + scale * (p.pos[1] - CENTER);
                for (run, state) in [("whole", &whole), ("resumed", &resumed)] {
                    let y = state[kind][id].pos[1];
                    assert!(
                        (y - expected).abs() < 10.0 * TOLERANCE,
                        "{style}, {run}, {kind} {id}: y = {y}, expected {expected}"
                    );
                }
            }
        }
    }
}

/// With `remap = false`, only the faces move, so nothing at rest and away from them may move.
#[test]
fn clumps_stay_when_only_the_faces_move() {
    let case = Case::new("faces_only", 0.0);
    let start = case.run("", &[stage("rest", 1, "")]);
    let deform = "deform = { y = { style = \"erate\", rate = -2.0 }, remap = false }\n";
    let squeeze = |steps: usize| [stage("squeeze", steps, deform)];
    let whole = case.run("", &squeeze(30));
    case.run("[restart]\ninterval = 9", &squeeze(30));
    keep_checkpoint(&case, 9);
    let resumed = case.run("[restart]\nread = true", &squeeze(20));
    for (run, end) in [("whole", whole), ("resumed", resumed)] {
        for (kind, start) in start.iter().enumerate() {
            let inner = start
                .iter()
                .filter(|(_, p)| (p.pos[1] - CENTER).abs() < 0.9);
            assert!(inner.clone().count() > 30);
            for (id, p) in inner {
                let moved = end[kind][id].pos[1] - p.pos[1];
                assert!(moved.abs() < TOLERANCE, "{run}, {kind} {id}: {moved}");
            }
        }
    }
}

/// Removes all checkpoints except that of `step`, as if the run had been killed after it.
fn keep_checkpoint(case: &Case, step: usize) {
    for file in std::fs::read_dir(case.dir.join("restart"))
        .unwrap()
        .flatten()
    {
        if file.file_name() != format!("restart_{step}_rank0.bin").as_str() {
            std::fs::remove_file(file.path()).unwrap();
        }
    }
}

/// Holds the particles in the upper half of the box with `fix`.
fn hold(fix: &str) -> String {
    format!(
        r#"
[[group]]
name = "held"
region = {{ type = "block", min = [-0.5, 0.5, -0.5], max = [1.5, 2.0, 1.5] }}
dynamic = false

[[{fix}]]
group = "held"
"#
    )
}

#[test]
fn held_clumps_stay_where_they_are() {
    for fix in ["freeze", "pin"] {
        let case = Case::new(fix, 0.0);
        let faster = SHEAR.replace("0.8", "2.0");
        let start = case.run(&hold(fix), &[stage("settle", 1, "")]);
        let stages = [stage("shear", 50, SHEAR), stage("faster", 50, &faster)];
        let end = case.run(&hold(fix), &stages);
        for (kind, (start, end)) in start.iter().zip(&end).enumerate() {
            // `[[freeze]]` stops a sphere only after the first step on the profile.
            let one_step = if kind == 0 { 1.0e-3 * 2.0 } else { 0.0 };
            let (mut held, mut free, mut partly) = (0, 0, 0);
            for (id, a) in start {
                let moved = end[id].pos[0] - a.pos[0];
                let moved = (moved - SIZE * (moved / SIZE).round()).abs();
                let y = a.pos[1] - CENTER;
                if y > 0.04 {
                    held += 1;
                    let limit = one_step * y + TOLERANCE;
                    assert!(moved < limit, "{fix}: {id} at y = {y} moved {moved}");
                } else if y < -0.04 {
                    free += 1;
                    let expected = -0.05 * (0.8 + 2.0) * y;
                    assert!((moved - expected).abs() < 0.02 * expected, "{fix}: {id}");
                } else {
                    partly += 1;
                }
            }
            assert!(held > 15 && free > 15, "{held} {free} {partly}");
        }
    }
}

/// Without contacts, the velocity changes only by the speed of the box at a y face.
#[test]
fn clumps_that_cross_the_y_face_stay_on_the_profile() {
    let case = Case::new("faces", 0.5);
    let start = case.run("", &[stage("settle", 1, "")]);
    let end = case.run("", &[stage("settle", 1, ""), stage("shear", 1000, SHEAR)]);
    for (start, end) in start.iter().zip(&end) {
        let mut crossed = 0;
        for (id, a) in start {
            let b = end[id];
            if (0..3).any(|d| d > 0 && (a.vel[d] - b.vel[d]).abs() > TOLERANCE) {
                continue; // It hit another particle.
            }
            let y = a.pos[1] + 1.0e-3 * a.vel[1];
            let change = b.vel[0] - a.vel[0] - 0.8 * (a.pos[1] - CENTER);
            let faces = change / (0.8 * SIZE);
            let moved = (y + 0.999 * a.vel[1] - b.pos[1]) / SIZE;
            assert!((faces.round() - faces).abs() < 1e-3, "{id}: {faces} faces");
            assert_eq!(faces.round(), -moved.round(), "{id}");
            crossed += i32::from(faces.round() != 0.0);
        }
        assert!(crossed > 3, "only {crossed} particles crossed a y face");
    }
}
