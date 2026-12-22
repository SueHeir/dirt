//! Rotating a loaded bond rigidly must rotate its force and moments and change nothing else.

use dirt_atom::DemAtom;
use dirt_bond::{
    bond_force, init_bond_history, init_breakage, init_plasticity, BondBreakage, BondConfig,
    BondHistoryStore, BondMetrics, BondPlasticity,
};
use dirt_test_utils::{ParticleFixture, ParticleSpec};
use grass_scheduler::prelude::*;
use soil_core::{
    toml, Atom, AtomDataRegistry, BondEntry, BondStore, Domain, ParticleSimScheduleSet,
    ParticlesWith, ScheduleSetupSet, Write,
};

type Vec3 = [f64; 3];

const HALF_LENGTH: f64 = 0.001;
const DT: f64 = 1.0e-7;
const LOAD_STEPS: usize = 200;
const TURN_STEPS: usize = 4000;
const TURN: f64 = std::f64::consts::FRAC_PI_2;

const ELASTIC: &str = "
youngs_modulus = 1.0e7
shear_modulus = 4.0e6
beta_normal = 0.0
beta_shear = 0.0
beta_twist = 0.0
beta_bending = 0.0
";
const PLASTIC: &str = "
[plasticity.bending]
kind = \"guo_bending\"
yield_stress = 7.5e4
";

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn rotate(v: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let (sin, cos) = angle.sin_cos();
    let along = v[0] * axis[0] + v[1] * axis[1] + v[2] * axis[2];
    let side = cross(axis, v);
    [0, 1, 2].map(|d| v[d] * cos + side[d] * sin + axis[d] * along * (1.0 - cos))
}

/// Relative spin of the second particle while loading, then a rigid turn about `axis`.
struct Motion {
    load: fn(f64) -> Vec3,
    axis: Vec3,
    step: usize,
}

fn prescribe(
    mut motion: ResMut<Motion>,
    mut atoms: ResMut<Atom>,
    particles: ParticlesWith<'_, Write<DemAtom>>,
) {
    let turned = motion.step.saturating_sub(LOAD_STEPS);
    let loading = motion.step < LOAD_STEPS;
    let rate = TURN / (TURN_STEPS as f64 * DT);
    let spin = if loading {
        [0.0; 3]
    } else {
        motion.axis.map(|a| a * rate)
    };
    particles.with(|mut dem| {
        for i in 0..2 {
            let start = [if i == 0 { -HALF_LENGTH } else { HALF_LENGTH }, 0.0, 0.0];
            let position = rotate(start, motion.axis, turned as f64 * DT * rate);
            atoms.pos[i] = position;
            atoms.vel[i] = cross(spin, position);
            atoms.force[i] = [0.0; 3];
            dem.torque[i] = [0.0; 3];
            dem.omega[i] = if loading && i == 1 {
                (motion.load)(motion.step as f64 / LOAD_STEPS as f64)
                    .map(|angle| angle / (LOAD_STEPS as f64 * DT))
            } else {
                spin
            };
        }
    });
    motion.step += 1;
}

/// Torque on each particle, then the force on the first.
fn loads(app: &grass_app::App) -> [Vec3; 3] {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let dem = registry.expect::<DemAtom>("loads");
    [dem.torque[0], dem.torque[1], atoms.force[0]]
}

fn assert_loads_turn_with_the_bond(name: &str, config: &str, load: fn(f64) -> Vec3) {
    for axis in [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
    ] {
        let mut fixture = ParticleFixture::pair(
            ParticleSpec::new(1, [-HALF_LENGTH, 0.0, 0.0], HALF_LENGTH),
            ParticleSpec::new(2, [HALF_LENGTH, 0.0, 0.0], HALF_LENGTH),
        )
        .with_timestep(DT)
        .build();
        let mut bonds = BondStore::new();
        for partner_tag in [2, 1] {
            bonds.bonds.push(vec![BondEntry {
                partner_tag,
                bond_type: 0,
                r0: 2.0 * HALF_LENGTH,
            }]);
        }
        fixture.register_atom_data(bonds);
        fixture.register_atom_data(BondHistoryStore::new());
        let mut domain = Domain::new();
        domain.size = [10.0; 3];

        let mut app = fixture.into_app();
        app.add_resource(toml::from_str::<BondConfig>(config).unwrap());
        app.add_resource(BondMetrics::default());
        app.add_resource(BondBreakage::default());
        app.add_resource(BondPlasticity::default());
        app.add_resource(domain);
        app.add_resource(Motion {
            load,
            axis,
            step: 0,
        });
        app.add_setup_system(init_breakage, ScheduleSetupSet::Setup);
        app.add_setup_system(init_plasticity, ScheduleSetupSet::Setup);
        app.add_setup_system(init_bond_history, ScheduleSetupSet::PostSetup);
        app.add_update_system(prescribe, ParticleSimScheduleSet::PreForce);
        app.add_update_system(bond_force, ParticleSimScheduleSet::Force);
        app.organize_systems();
        app.setup();

        for _ in 0..=LOAD_STEPS {
            app.run();
        }
        let before = loads(&app);
        for _ in 0..TURN_STEPS {
            app.run();
        }
        let after = loads(&app);

        for (before, after) in before.into_iter().zip(after) {
            let expected = rotate(before, axis, TURN);
            let size = before.iter().map(|v| v * v).sum::<f64>().sqrt();
            for d in 0..3 {
                assert!(
                    (after[d] - expected[d]).abs() <= 1.0e-6 * size + 1.0e-12,
                    "{name} turned about {axis:?}: {after:?}, expected {expected:?}"
                );
            }
        }
        assert!(
            before[0].iter().any(|v| *v != 0.0),
            "{name}: bond is unloaded"
        );
    }
}

#[test]
fn twist_turns_with_the_bond() {
    assert_loads_turn_with_the_bond("twist", ELASTIC, |_| [0.05, 0.0, 0.0]);
}

#[test]
fn bending_and_shear_turn_with_the_bond() {
    assert_loads_turn_with_the_bond("bend", ELASTIC, |_| [0.0, 0.03, 0.04]);
}

#[test]
fn plastic_bending_anchor_turns_with_the_bond() {
    let config = format!("{ELASTIC}{PLASTIC}");
    // Bend past yield, then unload part of the way.
    assert_loads_turn_with_the_bond("plastic bend", &config, |t| {
        if t < 0.75 {
            [0.0, 0.06, 0.08]
        } else {
            [0.0, -0.03, -0.04]
        }
    });
}
