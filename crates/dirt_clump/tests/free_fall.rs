//! A clump in free fall must accelerate at `g` without turning, whether or not its spheres overlap.

use dirt_atom::{CentralForce, DemAtom};
use dirt_clump::body::{integrate_body_final, integrate_body_initial};
use dirt_clump::{
    aggregate_clump_forces, insert_clump, ClumpAtom, ClumpDef, ClumpSphereConfig,
    MultisphereBodyStore,
};
use dirt_fixes::{apply_gravity, GravityConfig};
use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use soil_core::{Atom, AtomDataRegistry, ParticleSimScheduleSet};

const G: f64 = -9.81;
const DT: f64 = 1.0e-5;

fn initial(atoms: Res<Atom>, mut bodies: ResMut<MultisphereBodyStore>) {
    for body in &mut bodies.bodies {
        integrate_body_initial(body, atoms.dt);
    }
}

fn last(atoms: Res<Atom>, mut bodies: ResMut<MultisphereBodyStore>) {
    for body in &mut bodies.bodies {
        integrate_body_final(body, atoms.dt);
    }
}

fn clump(
    name: &str,
    spheres: &[([f64; 3], f64)],
) -> (Atom, AtomDataRegistry, MultisphereBodyStore) {
    let mut atoms = Atom::new();
    atoms.dt = DT;
    let mut registry = AtomDataRegistry::new();
    registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
    registry
        .register_for_atoms(ClumpAtom::new(), &atoms)
        .unwrap();
    let mut bodies = MultisphereBodyStore::new();
    let def = ClumpDef {
        name: name.into(),
        spheres: spheres
            .iter()
            .map(|&(offset, radius)| ClumpSphereConfig { offset, radius })
            .collect(),
    };
    insert_clump(
        &mut atoms,
        &registry,
        &mut bodies,
        &def,
        [0.0; 3],
        [0.0; 3],
        2500.0,
        0,
        1,
    );
    (atoms, registry, bodies)
}

/// Drop one clump and check its acceleration, rotation and mass bookkeeping.
fn assert_falls_at_g(name: &str, spheres: &[([f64; 3], f64)]) {
    let (atoms, registry, bodies) = clump(name, spheres);
    let body_mass = bodies.bodies[0].total_mass;
    let atom_mass: f64 = (0..spheres.len()).map(|i| atoms.mass[i]).sum();

    let mut app = App::new();
    app.add_resource(atoms);
    app.add_resource(registry);
    app.add_resource(bodies);
    app.add_resource(CentralForce::default());
    app.add_resource(GravityConfig {
        gx: 0.0,
        gy: 0.0,
        gz: G,
    });
    app.add_update_system(initial, ParticleSimScheduleSet::InitialIntegration);
    app.add_update_system(apply_gravity, ParticleSimScheduleSet::Force);
    app.add_update_system(aggregate_clump_forces, ParticleSimScheduleSet::PostForce);
    app.add_update_system(last, ParticleSimScheduleSet::FinalIntegration);
    app.organize_systems();
    app.run();
    let speed = |app: &App| {
        app.get_resource_ref::<MultisphereBodyStore>()
            .unwrap()
            .bodies[0]
            .com_vel[2]
    };
    let start = speed(&app);
    for _ in 0..100 {
        app.run();
    }
    let ratio = (speed(&app) - start) / (100.0 * DT * G);
    assert!((ratio - 1.0).abs() < 1.0e-12, "{name} falls at {ratio} g");
    let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();
    assert_eq!(bodies.bodies[0].omega, [0.0; 3], "{name} turns");
    assert!(
        (atom_mass / body_mass - 1.0).abs() < 1.0e-12,
        "{name}: sub-sphere mass {atom_mass:e}, body mass {body_mass:e}"
    );
}

#[test]
fn separate_spheres_fall_at_g() {
    assert_falls_at_g(
        "separate dimer",
        &[([-0.0015, 0.0, 0.0], 0.001), ([0.0015, 0.0, 0.0], 0.001)],
    );
}

#[test]
fn overlapping_spheres_fall_at_g() {
    assert_falls_at_g(
        "overlapping dimer",
        &[([-0.0003, 0.0, 0.0], 0.001), ([0.0003, 0.0, 0.0], 0.001)],
    );
}

#[test]
fn unequal_overlapping_spheres_fall_at_g() {
    assert_falls_at_g(
        "unequal trimer",
        &[
            ([-0.0004, 0.0, 0.0], 0.001),
            ([0.0009, 0.0002, 0.0], 0.0007),
            ([0.0004, -0.0006, 0.0003], 0.0005),
        ],
    );
}

#[test]
fn a_contact_force_keeps_its_lever_arm_under_gravity() {
    let (mut atoms, registry, bodies) = clump(
        "unequal dimer",
        &[([-0.0007, 0.0, 0.0], 0.002), ([0.0011, 0.0, 0.0], 0.0015)],
    );
    let weight = bodies.bodies[0].total_mass * G;
    atoms.force[1] = [0.0, 0.0, 2.0];

    let mut app = App::new();
    app.add_resource(atoms);
    app.add_resource(registry);
    app.add_resource(bodies);
    app.add_resource(CentralForce::default());
    app.add_resource(GravityConfig::default());
    app.add_update_system(apply_gravity, ParticleSimScheduleSet::Force);
    app.add_update_system(aggregate_clump_forces, ParticleSimScheduleSet::PostForce);
    app.organize_systems();
    app.run();

    let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();
    let body = &bodies.bodies[0];
    assert!((body.force[2] - (2.0 + weight)).abs() < 1.0e-14);
    assert!((body.torque[1] + 0.0011 * 2.0).abs() < 1.0e-16);
    assert_eq!([body.torque[0], body.torque[2]], [0.0; 2]);
}
