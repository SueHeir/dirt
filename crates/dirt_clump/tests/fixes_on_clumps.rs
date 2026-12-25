//! A fix must never turn the weight of a clump into a torque.
//!
//! Weight acts at the centre of mass, so the torque on a clump cannot depend on `g`. It does
//! if a fix overwrites or rescales `Atom::force` and leaves [`CentralForce`] unchanged.

use dirt_atom::{BodyMass, CentralForce, DemAtom};
use dirt_clump::{
    aggregate_clump_forces, insert_clump, ClumpAtom, ClumpDef, ClumpSphereConfig,
    MultisphereBodyStore,
};
use dirt_fixes::{apply_gravity, FixesPlugin, FixesRegistry, GravityConfig};
use dirt_test_utils::{make_group_registry, make_single_comm};
use grass_app::prelude::*;
use soil_core::{Atom, AtomDataRegistry, Config, ParticleSimScheduleSet, Real};
use soil_fixes::{PinRegistry, SoilFixesPlugin};

/// One configuration of every fix that DIRT and SOIL provide.
const FIXES: [&str; 8] = [
    "[[addforce]]\nfz = 0.01",
    "[[setforce]]\nfx = 0.02\nfz = 0.01",
    "[[move_linear]]\nvz = 0.1",
    "[[freeze]]",
    "[[viscous]]\ngamma = 0.01",
    "[[cundall]]\ngamma_l = 0.7\ngamma_a = 0.0",
    "[[nve_limit]]\nmax_displacement = 1.0e-9",
    "[[pin]]",
];

/// Number of configured fixes of each kind; a new kind of fix fails to compile here.
fn configured(app: &App) -> [usize; FIXES.len()] {
    let fixes = app.get_resource_ref::<FixesRegistry>().unwrap();
    let FixesRegistry {
        add_forces,
        set_forces,
        move_linears,
        freezes,
        viscous,
        cundall,
        nve_limit,
    } = &*fixes;
    let pins = app.get_resource_ref::<PinRegistry>().unwrap();
    let PinRegistry { pins } = &*pins;
    [
        add_forces.len(),
        set_forces.len(),
        move_linears.len(),
        freezes.len(),
        viscous.len(),
        cundall.len(),
        nve_limit.len(),
        pins.len(),
    ]
}

/// Torque on an unequal dimer after one step under `g`, a contact force and fix number `fix`.
fn torque(fix: usize, held: [bool; 2], g: f64) -> [f64; 3] {
    let mut atoms = Atom::new();
    let mut registry = AtomDataRegistry::new();
    registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
    registry
        .register_for_atoms(ClumpAtom::new(), &atoms)
        .unwrap();
    registry
        .register_for_atoms(BodyMass::default(), &atoms)
        .unwrap();
    let mut bodies = MultisphereBodyStore::new();
    let def = ClumpDef {
        name: "unequal dimer".into(),
        spheres: [(-0.0007, 0.002), (0.0011, 0.0015)]
            .map(|(x, radius)| ClumpSphereConfig {
                offset: [x, 0.0, 0.0],
                radius,
            })
            .to_vec(),
    };
    let falling = [0.0, 0.0, -0.1];
    insert_clump(
        &mut atoms,
        &registry,
        &mut bodies,
        &def,
        [0.0; 3],
        falling,
        2500.0,
        0,
        1,
    );
    atoms.dt = 1.0e-5;
    atoms.force[1] = [0.0, 0.0, -0.003];

    let mut app = App::new();
    let config = FIXES[fix].replacen("]]", "]]\ngroup = \"held\"", 1);
    app.add_resource(Config::from_str(&format!(
        "[[group]]\nname = \"held\"\n{config}"
    )));
    app.add_resource(make_group_registry("held", held.to_vec()));
    app.add_resource(make_single_comm());
    app.add_resource(atoms);
    app.add_resource(registry);
    app.add_resource(bodies);
    app.add_resource(CentralForce::default());
    app.add_resource(GravityConfig {
        gx: 0.0,
        gy: 0.0,
        gz: -g,
    });
    app.add_plugins(FixesPlugin).add_plugins(SoilFixesPlugin);
    app.add_update_system(apply_gravity, ParticleSimScheduleSet::Force);
    app.add_update_system(aggregate_clump_forces, ParticleSimScheduleSet::PostForce);
    let expected: [usize; FIXES.len()] = std::array::from_fn(|kind| (kind == fix) as usize);
    assert_eq!(configured(&app), expected, "{config}");
    app.organize_systems();
    app.run();
    let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();
    bodies.bodies[0].torque
}

#[test]
fn weight_applies_no_torque_under_any_fix() {
    for (fix, name) in FIXES.iter().enumerate() {
        for held in [[true, true], [true, false], [false, true]] {
            let light = torque(fix, held, 1.0);
            let heavy = torque(fix, held, 10.0);
            let change = (0..3)
                .map(|d| (heavy[d] - light[d]).abs())
                .fold(0.0, f64::max);
            let arm_times_weight = 1.0e-6;
            assert!(
                change < 8.0 * Real::EPSILON as f64 * arm_times_weight,
                "{name} on {held:?}: torque {light:?} at 1 g, {heavy:?} at 10 g"
            );
        }
    }
}
