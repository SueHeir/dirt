//! A restart keeps the bonds of its checkpoint and creates bonds only if none were ever asked for.
//!
//! MPI allows calls from one thread only, so this file has a single `#[test]`.

use std::{fs, path::PathBuf};

use dirt_core::prelude::*;
use soil_core::{
    BondStore, CommunicationPlugin, DomainPlugin, GroupPlugin, NeighborPlugin, RunPlugin,
};

/// Scratch directory holding a pair that touches and a particle that later meets it.
struct Case(PathBuf);

impl Case {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("dirt_bond_{name}_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        fs::write(
            dir.join("beads.csv"),
            "0.005,0.005,0.005\n0.007,0.005,0.005\n",
        )
        .unwrap();
        fs::write(dir.join("visitor.csv"), "0.00905,0.005,0.005\n").unwrap();
        fs::write(
            dir.join("beads.data"),
            "beads\n\n1 bonds\n\nBonds\n\n1 1 0 1\n",
        )
        .unwrap();
        Case(dir)
    }

    fn app(&self, bonds: &str, read: bool, interval: usize) -> App {
        let dir = self.0.display();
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
restitution = 0.5

[[particles.insert]]
source = "file"
file = "{dir}/beads.csv"
format = "csv"
material = "glass"
radius = 0.001
density = 2500.0
columns = {{ x = 0, y = 1, z = 2 }}

[[particles.insert]]
source = "file"
file = "{dir}/visitor.csv"
format = "csv"
material = "glass"
radius = 0.001
density = 2500.0
velocity_x = -1.0
columns = {{ x = 0, y = 1, z = 2 }}

[bonds]
{bonds}
youngs_modulus = 1.0e7
shear_modulus = 4.0e6

[restart]
interval = {interval}
read = {read}

[run]
steps = 1000
dt = 1.0e-6
"#
        )));
        app.add_resource(Input {
            filename: "bonds.toml".to_string(),
            output_dir: Some(dir.to_string()),
        });
        app.add_plugins(CommunicationPlugin)
            .add_plugins(DomainPlugin)
            .add_plugins(NeighborPlugin)
            .add_plugins(GroupPlugin)
            .add_plugins(RunPlugin)
            .add_plugins(PrintPlugin)
            .add_plugins(GranularDefaultPlugins)
            .add_plugins(DemBondPlugin);
        app.prepare();
        app
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Every bond as `(tag, partner tag)`, sorted.
fn bonds(app: &App) -> Vec<(u32, u32)> {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let store = registry.expect::<BondStore>("bonds");
    let mut bonds: Vec<_> = (0..atoms.nlocal() as usize)
        .flat_map(|i| store.bonds[i].iter().map(move |b| (i, b.partner_tag)))
        .map(|(i, partner)| (atoms.tag[i], partner))
        .collect();
    bonds.sort_unstable();
    bonds
}

const AUTO: &str = "auto_bond = true";
/// Breaks a bond as soon as it stretches.
const BRITTLE: &str =
    r#"breakage = { kind = "axial_strain", tensile = { kind = "constant", value = 1.0e-15 } }"#;

const PAIR: [(u32, u32); 2] = [(0, 1), (1, 0)];
/// The pair and the visitor, once it touches the pair.
const ALL_THREE: [(u32, u32); 4] = [(0, 1), (1, 0), (1, 2), (2, 1)];

fn from_file(case: &Case) -> String {
    let dir = case.0.display();
    format!("file = \"{dir}/beads.data\"\nformat = \"lammps_data\"")
}

/// Runs `steps` steps with a checkpoint every 100.
fn run(case: &Case, bonds: &str, read: bool, steps: usize) -> App {
    let mut app = case.app(bonds, read, 100);
    for _ in 0..steps {
        app.run();
    }
    app
}

fn checkpointed_bonds_are_not_created_again(name: &str, config: impl Fn(&Case) -> String) {
    let case = Case::new(name);
    let config = config(&case);
    let fresh = case.app(&config, true, 0);
    assert_eq!(bonds(&fresh), PAIR, "no checkpoint yet: a fresh start");

    for steps in [1, 201] {
        assert_eq!(bonds(&run(&case, &config, false, steps)), PAIR);
        for restart in [config.as_str(), AUTO, ""] {
            let restarted = case.app(restart, true, 0);
            assert_eq!(bonds(&restarted), PAIR, "{restart}: step {}", steps - 1);
        }
    }
}

fn bonds_first_asked_for_at_a_restart_are_created_once(
    name: &str,
    config: impl Fn(&Case) -> String,
    expected: &[(u32, u32)],
) {
    let case = Case::new(name);
    let config = config(&case);
    assert_eq!(bonds(&run(&case, "", false, 101)), []);
    assert_eq!(bonds(&run(&case, "", true, 100)), []);
    assert_eq!(bonds(&run(&case, &config, true, 100)), expected);
    assert_eq!(bonds(&case.app(&config, true, 0)), expected);
}

fn broken_bonds_stay_broken() {
    let case = Case::new("broken");
    let brittle = format!("{AUTO}\n{BRITTLE}");
    assert_eq!(bonds(&run(&case, &brittle, false, 301)), []);
    assert_eq!(bonds(&run(&case, "", true, 100)), []);
    assert_eq!(bonds(&case.app(AUTO, true, 0)), []);
}

#[test]
fn a_restart_follows_the_bonds_of_its_checkpoint() {
    checkpointed_bonds_are_not_created_again("auto", |_| AUTO.to_string());
    checkpointed_bonds_are_not_created_again("file", from_file);
    broken_bonds_stay_broken();
    let auto = |_: &Case| AUTO.to_string();
    bonds_first_asked_for_at_a_restart_are_created_once("late_auto", auto, &ALL_THREE);
    bonds_first_asked_for_at_a_restart_are_created_once("late_file", from_file, &PAIR);
}
