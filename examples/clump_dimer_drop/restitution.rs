//! A clump that is hit through its centre of mass must rebound like a sphere of its whole mass.
//!
//! An impact that misses the centre of mass also turns the clump. The mass that resists it is
//! then smaller than the body mass, so its restitution is not the configured one.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::Command;

const RADIUS: f64 = 0.001;
const DENSITY: f64 = 2500.0;
const SPEED: f64 = 0.2;
const CASE: &str = "CLUMP_RESTITUTION_CONFIG";
const OUTPUT: &str = "CLUMP_RESTITUTION_OUTPUT";
const PUSH: &str = "CLUMP_RESTITUTION_PUSH";

/// Half the distance between the sphere centres of each dimer.
const OVERLAPPING: f64 = 0.0006;
const SEPARATE: f64 = 0.0013;

const HERTZ: &str = "contact_model = \"hertz\"";
const HOOKE: &str = "contact_model = \"hooke\"";
const MDR: &str = "contact_model = \"mdr\"";

#[derive(Clone, Copy)]
enum Target {
    Wall,
    Twin,
}

#[derive(Clone)]
struct Case {
    model: &'static str,
    target: Target,
    /// Centre of the first sphere of each dimer; without one the bodies are single spheres.
    dimer: Option<[f64; 3]>,
    density: f64,
    ranks: usize,
    /// Centre of the impact along x.
    centre: f64,
    drift: f64,
    overlap_force: bool,
    extra: String,
    steps: usize,
}

impl Case {
    fn dimer(model: &'static str, target: Target, half_spacing: f64) -> Self {
        Case {
            model,
            target,
            dimer: Some([half_spacing, 0.0, 0.0]),
            density: DENSITY,
            ranks: 1,
            centre: 0.02,
            drift: 0.0,
            overlap_force: false,
            extra: String::new(),
            steps: 6000,
        }
    }

    /// The same impact between single spheres of mass `mass`.
    fn sphere(&self, mass: f64) -> Self {
        Case {
            dimer: None,
            density: mass / (4.0 / 3.0 * std::f64::consts::PI * RADIUS.powi(3)),
            ..self.clone()
        }
    }

    /// Start positions along x and speeds of the bodies.
    fn start(&self) -> Vec<(f64, f64)> {
        let reach = RADIUS + self.dimer.map_or(0.0, |offset| offset[0].abs());
        let gap = 0.0001;
        match self.target {
            Target::Wall => vec![(self.centre + reach + gap, -SPEED)],
            Target::Twin => vec![
                (self.centre + reach + gap, self.drift - SPEED),
                (self.centre - reach - gap, self.drift + SPEED),
            ],
        }
    }

    fn config(&self) -> String {
        let mut bodies = String::new();
        let definition = match self.dimer {
            Some(offset) => {
                let other = offset.map(|x| -x);
                format!(
                    "[[clump.definitions]]\nname = \"body\"\nspheres = [{{ offset = {offset:?}, radius = {RADIUS} }}, {{ offset = {other:?}, radius = {RADIUS} }}]\n"
                )
            }
            None => format!(
                "[[clump.definitions]]\nname = \"body\"\nspheres = [{{ offset = [0.0, 0.0, 0.0], radius = {RADIUS} }}]\n"
            ),
        };
        for (x, _) in self.start() {
            let low = [x.rem_euclid(0.04), 0.02, 0.02];
            let high = low.map(|c| c + 1.0e-15);
            bodies += &format!(
                "\n[[clump.insert]]\ndefinition = \"body\"\ncount = 1\ndensity = {density:e}\nmaterial = \"glass\"\nregion = {{ type = \"block\", min = {low:?}, max = {high:?} }}\n",
                density = self.density,
            );
        }
        let wall = match self.target {
            Target::Wall => format!(
                "[[wall]]\npoint_x = {}\npoint_y = 0.0\npoint_z = 0.0\nnormal_x = 1.0\nnormal_y = 0.0\nnormal_z = 0.0\nmaterial = \"glass\"\n",
                self.centre
            ),
            Target::Twin => String::new(),
        };
        format!(
            r#"
wall_model_fallback = true
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.04
y_low = 0.0
y_high = 0.04
z_low = 0.0
z_high = 0.04
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "periodic"

[neighbor]
skin_fraction = 1.2
bin_size = 0.003
sort_every = 100

[dem]
{model}

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e7
poisson_ratio = 0.3
restitution = 0.6
friction = 0.5
kn = 2.0e4
kt = 1.0e4
mdr_yield_stress = 1.0e9
mdr_damping = 0.3

{definition}
{bodies}
{wall}
{extra}

[[run]]
name = "run"
dt = 1.0e-6
steps = {steps}
thermo = {steps}
"#,
            ranks = self.ranks,
            model = self.model,
            extra = self.extra,
            steps = self.steps,
        )
    }

    fn run_in(&self, output: Option<&Path>) -> Outcome {
        let exe = std::env::current_exe().expect("test executable path");
        let mut command = if self.ranks == 1 {
            Command::new(exe)
        } else {
            let mut mpi = Command::new("mpirun");
            mpi.args(["--oversubscribe", "-n", &self.ranks.to_string()])
                .arg(exe);
            mpi
        };
        let speeds: Vec<String> = self.start().iter().map(|(_, v)| v.to_string()).collect();
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, self.config())
            .env(PUSH, speeds.join(" "));
        if self.overlap_force {
            command.env("DIRT_OVERLAP_FORCE", "1");
        }
        if let Some(output) = output {
            command.env(OUTPUT, output);
        }
        let output = command.output().expect("start the child simulation");
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success(),
            "{text}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut speeds = BTreeMap::new();
        let mut mass = 0.0;
        let mut spin = 0.0;
        for (_, row) in text.lines().filter_map(|line| line.split_once("BODY ")) {
            let row: Vec<f64> = row.split(' ').map(|x| x.parse().unwrap()).collect();
            mass = row[1];
            speeds.insert(row[0] as u32, row[2]);
            spin = row[3];
        }
        let speeds: Vec<f64> = speeds.into_values().collect();
        assert_eq!(speeds.len(), self.start().len(), "{text}");
        let restitution = match self.target {
            Target::Wall => speeds[0] / SPEED,
            Target::Twin => (speeds[0] - speeds[1]) / (2.0 * SPEED),
        };
        Outcome {
            restitution,
            mass,
            spin,
        }
    }

    fn run(&self) -> Outcome {
        self.run_in(None)
    }
}

#[derive(Debug)]
struct Outcome {
    restitution: f64,
    mass: f64,
    /// Angular velocity about z of the last body.
    spin: f64,
}

/// Allowed difference in restitution; a contact force carries the rounding of stored positions.
fn tolerance() -> f64 {
    f64::max(1.0e-9, 1.0e4 * Real::EPSILON as f64)
}

/// Checks the rebound of `case` against single spheres of the same mass.
fn assert_rebounds_like_a_sphere(case: &Case) {
    let clump = case.run();
    let sphere = case.sphere(clump.mass).run();
    assert!((0.2..0.95).contains(&sphere.restitution), "{sphere:?}");
    assert!(
        (clump.restitution - sphere.restitution).abs() < tolerance(),
        "{}: {clump:?}, sphere of the same mass: {sphere:?}",
        case.model
    );
}

fn push(mut bodies: ResMut<MultisphereBodyStore>) {
    let speeds = std::env::var(PUSH).expect("speeds of the bodies");
    let speeds: Vec<f64> = speeds.split(' ').map(|x| x.parse().unwrap()).collect();
    for body in &mut bodies.bodies {
        body.com_vel[0] = speeds[body.id as usize - 1];
    }
}

fn report(bodies: Res<MultisphereBodyStore>, run: Res<RunConfig>, mut step: Local<u32>) {
    *step += 1;
    if *step != run.current_stage(0).steps {
        return;
    }
    for b in &bodies.bodies {
        println!(
            "\nBODY {} {:e} {:e} {:e}",
            b.id, b.total_mass, b.com_vel[0], b.omega[2]
        );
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
        .add_plugins(WallPlugin)
        .add_plugins(ClumpPlugin);
    app.add_setup_system(push, ScheduleSetupSet::PostSetup);
    app.add_update_system(report, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();
}

fn assert_central_impacts(target: Target) {
    for half_spacing in [OVERLAPPING, SEPARATE] {
        for model in [HERTZ, HOOKE, MDR] {
            assert_rebounds_like_a_sphere(&Case::dimer(model, target, half_spacing));
        }
    }
}

#[test]
fn a_central_impact_on_a_wall_has_the_restitution_of_a_sphere() {
    assert_central_impacts(Target::Wall);
}

#[test]
fn a_central_impact_on_a_clump_has_the_restitution_of_a_sphere() {
    assert_central_impacts(Target::Twin);
}

#[test]
fn the_overlapped_force_path_gives_the_same_restitution() {
    for half_spacing in [OVERLAPPING, SEPARATE] {
        let case = Case {
            overlap_force: true,
            ..Case::dimer(HERTZ, Target::Twin, half_spacing)
        };
        assert_rebounds_like_a_sphere(&case);
    }
}

/// The pair drifts through the periodic rank boundary, so both bodies migrate and meet as ghosts.
#[cfg(feature = "mpi_backend")]
#[test]
fn an_impact_between_ranks_has_the_restitution_of_a_sphere() {
    for half_spacing in [OVERLAPPING, SEPARATE] {
        for (centre, drift) in [(0.0, 0.0), (0.0, 0.5), (0.0395, 1.0), (0.0205, -1.0)] {
            for overlap_force in [false, true] {
                let case = Case {
                    ranks: 2,
                    centre,
                    drift,
                    overlap_force,
                    ..Case::dimer(HERTZ, Target::Twin, half_spacing)
                };
                let clump = case.run();
                let sphere = Case {
                    ranks: 1,
                    ..case.sphere(clump.mass)
                }
                .run();
                assert!(
                    (clump.restitution - sphere.restitution).abs() < tolerance(),
                    "{half_spacing} at {centre} with drift {drift}: {clump:?}, {sphere:?}"
                );
            }
        }
    }
}

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("dirt_clump_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn assert_restarts(ranks: usize) {
    for half_spacing in [OVERLAPPING, SEPARATE] {
        for target in [Target::Wall, Target::Twin] {
            let scratch = Scratch::new(&format!("restart_{ranks}_{}", half_spacing * 1.0e4));
            let with = |restart: &str, steps: usize| Case {
                ranks,
                extra: format!("[restart]\n{restart}"),
                steps,
                ..Case::dimer(HERTZ, target, half_spacing)
            };
            with("interval = 50", 101).run_in(Some(&scratch.0));
            let case = with("read = true", 6000);
            let clump = case.run_in(Some(&scratch.0));
            let sphere = Case {
                ranks: 1,
                extra: String::new(),
                ..case.sphere(clump.mass)
            }
            .run();
            assert!(
                (clump.restitution - sphere.restitution).abs() < tolerance(),
                "{ranks} ranks: {clump:?}, sphere of the same mass: {sphere:?}"
            );
        }
    }
}

#[test]
fn an_impact_after_a_restart_has_the_restitution_of_a_sphere() {
    assert_restarts(1);
}

#[cfg(feature = "mpi_backend")]
#[test]
fn an_impact_after_a_restart_on_two_ranks_has_the_restitution_of_a_sphere() {
    assert_restarts(2);
}

/// A dimer that lands flat has two contacts, and each one is damped with the whole mass.
#[test]
fn a_flat_landing_loses_more_energy_than_the_impact_of_a_sphere() {
    let flat = Case {
        dimer: Some([0.0, SEPARATE, 0.0]),
        ..Case::dimer(HERTZ, Target::Wall, SEPARATE)
    };
    let clump = flat.run();
    let sphere = flat.sphere(clump.mass).run();
    assert!(clump.spin.abs() < 1.0e-9, "{clump:?}");
    assert!(
        clump.restitution < sphere.restitution - 0.05,
        "{clump:?}, {sphere:?}"
    );
}

/// The normal velocity of the contact point, not of the centre of mass, defines restitution here.
#[test]
fn an_off_centre_impact_loses_more_energy_than_the_impact_of_a_sphere() {
    let lever = SEPARATE / 2.0_f64.sqrt();
    let tilted = Case {
        dimer: Some([-lever, lever, 0.0]),
        steps: 1000,
        ..Case::dimer(HERTZ, Target::Wall, SEPARATE)
    };
    let clump = tilted.run();
    let sphere = tilted.sphere(clump.mass).run();
    let restitution = clump.restitution - clump.spin * lever / SPEED;
    assert!(clump.spin.abs() > 1.0, "{clump:?}");
    assert!(
        restitution > 0.0 && restitution < sphere.restitution - 0.05,
        "{restitution} at the contact, {clump:?}, {sphere:?}"
    );
}
