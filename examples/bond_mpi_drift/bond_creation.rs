//! The bonds created at setup must not depend on the rank layout, and each pair has one bond.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::prelude::*;
use soil_core::BondStore;
use std::collections::BTreeMap;
use std::path::PathBuf;
use std::process::{Command, Output};

#[path = "../run/time_limit.rs"]
mod time_limit;

const CASE: &str = "BOND_CREATION_CONFIG";
const OUTPUT: &str = "BOND_CREATION_OUTPUT";
/// Beads along each axis; the bar closes on itself across the periodic x faces.
const BEADS: [usize; 3] = [8, 2, 2];
const SPACING: f64 = 0.002;
const STEPS: u32 = 400;

const AUTO: &str = "auto_bond = true\nbond_tolerance = 1.01";

/// Every bond as `(tag, partner tag, type)` with its rest length, and the motion of each bead.
#[derive(Debug, Default, PartialEq)]
struct State {
    bonds: BTreeMap<(u32, u32, u32), f64>,
    motion: BTreeMap<u32, [f64; 6]>,
}

struct Case {
    dir: PathBuf,
}

impl Case {
    /// Writes the beads, and a bond file with the bonds along x, which have type 3.
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("bond_creation_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let [nx, ny, nz] = BEADS;
        let mut beads = String::new();
        let mut bonds = String::new();
        for tag in 0..nx * ny * nz {
            let index = [tag % nx, tag / nx % ny, tag / (nx * ny)];
            let [x, y, z] = index.map(|i| (i as f64 + 0.5) * SPACING);
            let speed = |k: usize| 0.2 * ((tag * k) as f64).sin();
            beads += &format!("{x},{y},{z},{},{},{}\n", speed(1), speed(2), speed(3));
            let next = tag - index[0] + (index[0] + 1) % nx;
            bonds += &format!("{} 3 {tag} {next}\n", tag + 1);
        }
        std::fs::write(dir.join("beads.csv"), beads).unwrap();
        std::fs::write(dir.join("beads.data"), format!("bar\n\nBonds\n\n{bonds}")).unwrap();
        Case { dir }
    }

    fn file(&self) -> String {
        format!("file = \"{}/beads.data\"", self.dir.display())
    }

    /// Starts a run with extra lines in `[neighbor]` and `[restart]`.
    fn start(&self, bonds: &str, grid: [usize; 3], neighbor: &str, restart: &str) -> Output {
        let [x, y, z] = grid;
        let config = format!(
            r#"
[comm]
processors_x = {x}
processors_y = {y}
processors_z = {z}

[domain]
x_low = 0.0
x_high = 0.016
y_low = -0.002
y_high = 0.006
z_low = -0.002
z_high = 0.006
boundary_x = "periodic"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = 0.002
{neighbor}

[restart]
{restart}

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.5
friction = 0.3

[[particles.insert]]
source = "file"
file = "{dir}/beads.csv"
format = "csv"
material = "glass"
radius = 0.001
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, vx = 3, vy = 4, vz = 5 }}

[bonds]
{bonds}
youngs_modulus = 1.0e7
shear_modulus = 4.0e6

[[run]]
dt = 1.0e-6
steps = {STEPS}
"#,
            dir = self.dir.display()
        );
        let exe = std::env::current_exe().expect("test executable path");
        let ranks: usize = grid.iter().product();
        let mut command = if ranks == 1 {
            Command::new(exe)
        } else {
            let mut mpi = Command::new("mpirun");
            mpi.args(["--oversubscribe", "-n", &ranks.to_string()])
                .arg(exe);
            mpi
        };
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, config)
            .env(OUTPUT, &self.dir);
        time_limit::output(&mut command)
    }

    fn run(&self, bonds: &str, grid: [usize; 3]) -> State {
        let ranks: usize = grid.iter().product();
        let output = self.start(bonds, grid, "", "");
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let mut state = State::default();
        for rank in 0..ranks {
            let text = std::fs::read_to_string(self.dir.join(format!("state_{rank}"))).unwrap();
            for line in text.lines() {
                let row: Vec<f64> = line.split(' ').map(|x| x.parse().unwrap()).collect();
                if let [tag, partner, bond_type, r0] = row[..] {
                    let bond = (tag as u32, partner as u32, bond_type as u32);
                    assert_eq!(state.bonds.insert(bond, r0), None, "{bond:?} exists twice");
                } else {
                    let motion = row[1..].try_into().unwrap();
                    state.motion.insert(row[0] as u32, motion);
                }
            }
        }
        state
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// Writes the bonds after the first step and the motion after the last one.
fn write_state(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<BondStore>>,
    comm: Res<CommResource>,
    mut rows: Local<String>,
    mut step: Local<u32>,
) {
    *step += 1;
    let nlocal = atoms.nlocal() as usize;
    if *step == 1 {
        particles.with(|store| {
            for i in 0..nlocal {
                for b in &store.bonds[i] {
                    let (tag, partner) = (atoms.tag[i], b.partner_tag);
                    *rows += &format!("{tag} {partner} {} {:e}\n", b.bond_type, b.r0);
                }
            }
        });
    }
    if *step == STEPS {
        for i in 0..nlocal {
            let [x, y, z] = atoms.pos[i];
            let [vx, vy, vz] = atoms.vel[i];
            *rows += &format!("{} {x:e} {y:e} {z:e} {vx:e} {vy:e} {vz:e}\n", atoms.tag[i]);
        }
        let dir = std::env::var(OUTPUT).unwrap();
        std::fs::write(format!("{dir}/state_{}", comm.rank()), &*rows).unwrap();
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
        .add_plugins(DemBondPlugin);
    app.add_update_system(write_state, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();
}

/// Largest difference in velocity between two states, in m/s.
fn velocity_difference(a: &State, b: &State) -> f64 {
    let pairs = a.motion.iter().map(|(tag, row)| (row, &b.motion[tag]));
    pairs
        .flat_map(|(a, b)| (3..6).map(move |d| (a[d] - b[d]).abs()))
        .fold(0.0, f64::max)
}

#[cfg(feature = "mpi_backend")]
fn assert_the_rank_layout_does_not_matter(name: &str, bonds: impl Fn(&Case) -> String, n: usize) {
    let case = Case::new(name);
    let bonds = bonds(&case);
    let expected = case.run(&bonds, [1, 1, 1]);
    assert_eq!(expected.bonds.len(), 2 * n, "each bond is stored twice");
    for grid in [[2, 1, 1], [4, 1, 1], [2, 2, 1]] {
        let state = case.run(&bonds, grid);
        let (made, wanted) = (state.bonds.len(), expected.bonds.len());
        assert_eq!(state.bonds, expected.bonds, "{grid:?}: {made} of {wanted}");
        let error = velocity_difference(&state, &expected);
        println!("{name} on {grid:?}: velocity off by {error:e}");
        // Stored positions round the bond force: stiffness 1.6e4 N/m on 1e-5 kg for 0.4 ms.
        let tolerance = f64::max(1.0e-10, 1.0e4 * Real::EPSILON as f64);
        assert!(error < tolerance, "{grid:?}: off by {error:e} m/s");
    }
}

/// Bonds between touching beads: 32 along x, 16 along y and 16 along z.
const TOUCHING: usize = 64;

#[cfg(feature = "mpi_backend")]
#[test]
fn touching_beads_on_two_ranks_are_bonded() {
    assert_the_rank_layout_does_not_matter("auto", |_| AUTO.to_string(), TOUCHING);
}

#[cfg(feature = "mpi_backend")]
#[test]
fn listed_beads_on_two_ranks_are_bonded() {
    assert_the_rank_layout_does_not_matter("file", Case::file, 32);
}

#[test]
fn a_pair_that_touches_and_is_listed_gets_one_bond() {
    let case = Case::new("both");
    let auto = case.run(AUTO, [1, 1, 1]);
    let both = case.run(&format!("{AUTO}\n{}", case.file()), [1, 1, 1]);
    assert_eq!(both.bonds.len(), 2 * TOUCHING);
    let error = velocity_difference(&both, &auto);
    assert!(
        error == 0.0,
        "the extra list changes the motion by {error:e}"
    );
    let listed = both.bonds.keys().filter(|(_, _, kind)| *kind == 3);
    assert_eq!(listed.count(), 2 * 32, "a listed bond keeps its type");
}

#[test]
fn bonds_need_newton_on() {
    let case = Case::new("newton");
    let grids: &[[usize; 3]] = if cfg!(feature = "mpi_backend") {
        &[[1, 1, 1], [2, 1, 1]]
    } else {
        &[[1, 1, 1]]
    };
    for &grid in grids {
        let refused = |bonds: &str, restart: &str| {
            let output = case.start(bonds, grid, "newton = false", restart);
            let errors = String::from_utf8_lossy(&output.stderr);
            let explained = errors.contains("bonds need `newton = true` in [neighbor]");
            assert!(
                explained != output.status.success(),
                "a refusal must give the reason: {errors}"
            );
            explained
        };
        assert!(refused(AUTO, ""), "touching beads on {grid:?}");
        assert!(refused(&case.file(), ""), "listed beads on {grid:?}");
        assert!(!refused("", ""), "a run without bonds on {grid:?}");

        let written = case.start(AUTO, grid, "", "interval = 100");
        assert!(written.status.success());
        assert!(refused("", "read = true"), "a checkpoint on {grid:?}");
        std::fs::remove_dir_all(case.dir.join("restart")).unwrap();
    }
}
