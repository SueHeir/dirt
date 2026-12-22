//! The example's contact kernel must keep contact history when the neighbor list swaps a pair.
//!
//! MPI allows calls from one thread only, so only one `#[test]` here may call `gas`.

#[allow(dead_code)] // The example uses more of this module than the tests do.
mod contact;

use contact::{quiescent_contact_force, QcStore, QuiescentContactPlugin, MODE_ACTIVE, MODE_ASLEEP};
use dirt_atom::{DemAtom, Elastic, Friction, Material, MaterialTable, Twisting};
use dirt_core::prelude::*;
use dirt_core::soil_core::{
    CommunicationPlugin, DomainPlugin, GroupPlugin, NeighborPlugin, RunPlugin,
};
use dirt_test_utils::{ParticleFixture, ParticleSpec};
use std::any::TypeId;

const GAS_STEPS: usize = 4000;

/// Dense frictional gas in a small periodic box, with bins small enough to swap pairs often.
fn gas(contact: impl Plugin + 'static) -> App {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
[domain]
x_high = 0.012
y_high = 0.012
z_high = 0.012
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "periodic"

[neighbor]
skin_fraction = 1.2
bin_size = 0.0008

[dem]
contact_model = "hertz"
rolling_model = "sds"
twisting_model = "sds"

[[dem.materials]]
name = "glass"
youngs_mod = 7.0e7
poisson_ratio = 0.245
restitution = 0.9
friction = 0.3
rolling_friction = 0.1
twisting_friction = 0.1
rolling_stiffness = 1.0e-3
twisting_stiffness = 1.0e-3

[[particles.insert]]
material = "glass"
count = 80
radius = 0.001
density = 2500.0
velocity = 0.2
region = {{ type = "block", min = [0.001, 0.001, 0.001], max = [0.011, 0.011, 0.011] }}
seed = 11

[run]
steps = {GAS_STEPS}
dt = 1.0e-6
"#
    )));
    app.add_resource(Input {
        filename: "gas.toml".to_string(),
        output_dir: None,
    });
    app.add_plugins(CommunicationPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(DemAtomPlugin)
        .add_plugins(DemAtomInsertPlugin)
        .add_plugins(VelocityVerletPlugin::new())
        .add_plugins(contact)
        .add_plugins(RotationalDynamicsPlugin);
    app.prepare();
    for _ in 0..GAS_STEPS {
        app.run();
    }
    app
}

/// Velocity and angular velocity of every particle, indexed by tag.
fn motion(app: &App) -> Vec<[f64; 6]> {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let dem = registry.expect::<DemAtom>("motion");
    let mut rows = vec![[0.0; 6]; atoms.nlocal() as usize];
    for i in 0..rows.len() {
        let row = &mut rows[atoms.tag[i] as usize];
        for d in 0..3 {
            row[d] = atoms.vel[i][d] as f64;
            row[d + 3] = dem.omega[i][d];
        }
    }
    rows
}

#[test]
fn gas_moves_as_with_the_library_kernel() {
    let library = motion(&gas(HertzMindlinContactPlugin));
    let example = motion(&gas(QuiescentContactPlugin));
    for column in 0..6 {
        let scale = library.iter().map(|r| r[column].abs()).fold(0.0, f64::max);
        let worst = library
            .iter()
            .zip(&example)
            .map(|(a, b)| (a[column] - b[column]).abs())
            .fold(0.0, f64::max);
        assert!(
            worst <= 1.0e-9 * scale,
            "column {column}: difference {worst:e} on a scale of {scale:e}"
        );
    }
}

/// Two touching particles with tags 0 and 1, sliding and twisting against each other.
struct Pair(App);

impl Pair {
    fn new() -> Self {
        let mut materials = MaterialTable::new();
        materials.twisting_model = "sds".into();
        materials
            .add(
                Material::new("grain", Elastic::new(7.0e7, 0.25, 0.9))
                    .with_friction(Friction {
                        sliding: 0.5,
                        rolling: 0.0,
                        twisting: 0.3,
                    })
                    .with_twisting(Twisting::Sds {
                        stiffness: 1.0e-4,
                        damping: 0.0,
                    }),
            )
            .unwrap();
        materials.build_pair_tables();
        let mut fixture = ParticleFixture::pair(
            ParticleSpec::new(0, [0.0; 3], 0.001),
            ParticleSpec::new(1, [0.00199, 0.0, 0.0], 0.001),
        )
        .with_timestep(1.0e-6)
        .build();
        fixture.materials = materials;
        fixture.atom.vel[1] = [0.0, 0.01, 0.0];
        let mut store = QcStore::new();
        store.ensure_len(2);
        fixture.register_atom_data(store);
        let mut app =
            fixture.into_scheduled_app(quiescent_contact_force, ParticleSimScheduleSet::Force);
        app.organize_systems();
        let mut pair = Pair(app);
        pair.spin(5.0);
        pair
    }

    fn edit<R: 'static>(&self, change: impl FnOnce(&mut R)) {
        let cell = self.0.resource_cell(TypeId::of::<R>()).unwrap();
        change(cell.borrow_mut().downcast_mut().unwrap());
    }

    fn spin(&mut self, omega: f64) {
        let registry = self.0.get_resource_ref::<AtomDataRegistry>().unwrap();
        registry.expect_mut::<DemAtom>("spin").omega[1][0] = omega;
    }

    /// Stops all motion, so stored history is the only source of tangential load.
    fn stop(&mut self) {
        self.spin(0.0);
        self.edit(|atoms: &mut Atom| atoms.vel[1] = [0.0; 3]);
    }

    fn separate(&mut self, distance: f64) {
        self.edit(|atoms: &mut Atom| atoms.pos[1][0] = distance as _);
    }

    /// Lists the pair with particle `owner` as `i`.
    fn list_from(&mut self, owner: usize) {
        self.edit(|neighbor: &mut Neighbor| {
            neighbor.newton = true;
            neighbor.neighbor_offsets = if owner == 0 {
                vec![0, 1, 1]
            } else {
                vec![0, 0, 1]
            };
            neighbor.neighbor_indices = vec![1 - owner as u32];
        });
    }

    fn set_modes(&mut self, modes: [u8; 2]) {
        let registry = self.0.get_resource_ref::<AtomDataRegistry>().unwrap();
        let mut store = registry.expect_mut::<QcStore>("modes");
        store.sleep_skip_on = true;
        store.mode[..2].copy_from_slice(&modes);
    }

    fn entries(&self) -> usize {
        let registry = self.0.get_resource_ref::<AtomDataRegistry>().unwrap();
        let store = registry.expect::<QcStore>("entries");
        store.contacts.iter().map(Vec::len).sum()
    }

    /// Force and torque on particle 0 over `steps` evaluations; returns the last.
    fn load(&mut self, steps: usize) -> [f64; 6] {
        let mut load = [0.0; 6];
        for _ in 0..steps {
            self.edit(|atoms: &mut Atom| (0..2).for_each(|i| atoms.force[i] = [0.0; 3]));
            self.edit(|registry: &mut AtomDataRegistry| registry.zero_all(2));
            self.0.run();
            let atoms = self.0.get_resource_ref::<Atom>().unwrap();
            let registry = self.0.get_resource_ref::<AtomDataRegistry>().unwrap();
            let dem = registry.expect::<DemAtom>("load");
            for d in 0..3 {
                load[d] = atoms.force[0][d] as f64;
                load[d + 3] = dem.torque[0][d];
            }
        }
        load
    }
}

fn assert_same(a: [f64; 6], b: [f64; 6]) {
    for (x, y) in a.iter().zip(&b) {
        assert!((x - y).abs() <= 1.0e-12 * x.abs(), "{a:?} vs {b:?}");
    }
}

#[test]
fn springs_and_twist_survive_a_swap() {
    let mut pair = Pair::new();
    pair.load(100);
    pair.stop();
    let before = pair.load(1);
    assert!(before[1] != 0.0 && before[3] != 0.0, "{before:?}");
    pair.list_from(1);
    assert_same(before, pair.load(1));
    assert_eq!(pair.entries(), 1);
}

#[test]
fn history_survives_a_swap_while_both_sleep() {
    let mut pair = Pair::new();
    pair.load(100);
    pair.stop();
    let before = pair.load(1);
    pair.set_modes([MODE_ASLEEP; 2]);
    pair.list_from(1);
    assert_eq!(pair.load(3), [0.0; 6]);
    pair.set_modes([MODE_ACTIVE, MODE_ASLEEP]);
    assert_same(before, pair.load(1));
    assert_eq!(pair.entries(), 1);
}

#[test]
fn a_contact_that_opens_beside_a_sleeper_is_forgotten() {
    let mut pair = Pair::new();
    pair.load(100);
    pair.stop();
    pair.set_modes([MODE_ASLEEP, MODE_ACTIVE]);
    pair.separate(0.0021);
    pair.load(1);
    assert_eq!(pair.entries(), 0);
}
