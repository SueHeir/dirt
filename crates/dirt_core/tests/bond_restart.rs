//! A restart must take its bonds from the checkpoint and create none.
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

    fn app(&self, bonds: &str, read: bool) -> App {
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
"#,
            interval = if read { 0 } else { 100 },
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

fn assert_restart_keeps_bonds(name: &str, config: impl Fn(&Case) -> String) {
    let pair = [(0, 1), (1, 0)];
    let case = Case::new(name);
    let config = config(&case);

    let mut app = case.app(&config, true);
    assert_eq!(bonds(&app), pair, "no checkpoint yet: a fresh start");
    app.run();

    for steps in [1, 201] {
        let mut app = case.app(&config, false);
        for _ in 0..steps {
            app.run();
        }
        assert_eq!(bonds(&app), pair);
        let restarted = case.app(&config, true);
        assert_eq!(bonds(&restarted), pair, "checkpoint of step {}", steps - 1);
    }
}

#[test]
fn checkpointed_bonds_are_not_created_again() {
    assert_restart_keeps_bonds("auto", |_| "auto_bond = true".to_string());
    assert_restart_keeps_bonds("file", |case| {
        format!(
            "file = \"{}/beads.data\"\nformat = \"lammps_data\"",
            case.0.display()
        )
    });
}
