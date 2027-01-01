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
            .env(CASE, config)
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
        assert_eq!(state.each_ref().map(BTreeMap::len), [PARTICLES; 2]);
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
