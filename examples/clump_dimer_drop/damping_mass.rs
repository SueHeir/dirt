//! A clump sphere must feel the contact load of a single sphere with the mass of its whole body.
//!
//! MPI allows calls from one thread only, so this file has a single `#[test]`.

use std::path::Path;

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use soil_core::{CommunicationPlugin, DomainPlugin, GroupPlugin, NeighborPlugin, RunPlugin};

const RADIUS: f64 = 0.001;
const DENSITY: f64 = 2500.0;
/// Half the distance between the two spheres of a dimer, which do not overlap.
const HALF_SPACING: f64 = 0.0013;
const OVERLAP: f64 = 2.0e-5;
/// Height of the wall surface below the upper sphere.
const SURFACE: f64 = 0.01;

const UPPER: [f64; 3] = [0.02, 0.02, SURFACE + RADIUS - OVERLAP];
const LOWER: [f64; 3] = [0.02, 0.02, SURFACE - RADIUS];

/// Distance by which the lower body is inserted too low, because insertion refuses contacts.
const DROP: f64 = 0.004;

const PLANE: &str = "point_z = 0.01\nnormal_z = 1.0";
const CYLINDER: &str = "type = \"cylinder\"\naxis = \"y\"\ncenter = [0.02, 0.0]\nradius = 0.01";
const SPHERE: &str = "type = \"sphere\"\ncenter = [0.02, 0.02, 0.0]\nradius = 0.01";
const REGION: &str = "type = \"region\"\nregion = { type = \"block\", min = [0.0, 0.0, 0.0], max = [0.04, 0.04, 0.01] }";
const MESH: &str = "type = \"mesh\"\ntwo_sided = true\nfile = ";

const SHEET: &str = "solid sheet
facet normal 0 0 1
outer loop
vertex 0.0 0.0 0.01
vertex 0.04 0.0 0.01
vertex 0.04 0.04 0.01
endloop
endfacet
facet normal 0 0 1
outer loop
vertex 0.0 0.0 0.01
vertex 0.04 0.04 0.01
vertex 0.0 0.04 0.01
endloop
endfacet
endsolid sheet
";

/// One sphere of a dimer, or a single sphere with the mass of that dimer.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Dimer,
    Single,
}

/// Inserts a body with a sphere at `position`; a dimer extends to `side` along y.
fn body(kind: Kind, position: [f64; 3], side: f64) -> String {
    let region = |p: [f64; 3]| {
        let high = p.map(|c| c + 1.0e-15);
        format!("region = {{ type = \"block\", min = {p:?}, max = {high:?} }}")
    };
    match kind {
        Kind::Dimer => {
            let [x, y, z] = position;
            let region = region([x, y + side * HALF_SPACING, z]);
            format!(
                "[[clump.insert]]\ndefinition = \"dimer\"\ncount = 1\ndensity = {DENSITY}\nmaterial = \"glass\"\n{region}\n"
            )
        }
        Kind::Single => format!(
            "[[particles.insert]]\ncount = 1\nradius = {RADIUS}\ndensity = {}\nmaterial = \"glass\"\n{}\n",
            2.0 * DENSITY,
            region(position)
        ),
    }
}

/// Lifts the lower body to the upper one.
fn lift(mut atoms: ResMut<Atom>, mut bodies: ResMut<MultisphereBodyStore>) {
    let height = LOWER[2] - 0.5 * DROP;
    for position in atoms.pos.iter_mut() {
        if (position[2] as f64) < height {
            position[2] += DROP as Real;
        }
    }
    for body in &mut bodies.bodies {
        if body.com_pos[2] < height {
            body.com_pos[2] += DROP;
        }
    }
}

/// Moves the touching spheres into a contact that slides, rolls and twists.
fn set_contact(mut atoms: ResMut<Atom>, particles: ParticlesWith<'_, Write<dirt_atom::DemAtom>>) {
    particles.with(|mut dem| {
        for i in 0..atoms.len() {
            for (position, velocity, omega) in [
                (UPPER, [0.01, 0.02, -0.05], [3.0, -2.0, 4.0]),
                (LOWER, [0.0, -0.01, 0.03], [-1.0, 2.0, 1.0]),
            ] {
                let near = |d: usize| (atoms.pos[i][d] as f64 - position[d]).abs() < 1.0e-6;
                if (0..3).all(near) {
                    atoms.pos[i] = position.map(|x| x as Real);
                    atoms.vel[i] = velocity.map(|x| x as Real);
                    dem.omega[i] = omega;
                }
            }
        }
    });
}

#[derive(Default)]
struct Load([f64; 6]);

/// Records the force and the torque on the upper sphere.
fn record(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<dirt_atom::DemAtom>>,
    mut load: ResMut<Load>,
) {
    particles.with(|dem| {
        let upper = UPPER.map(|x| x as Real);
        let i = (0..atoms.len()).find(|&i| atoms.pos[i] == upper).unwrap();
        let [fx, fy, fz] = atoms.force[i].map(|x| x as f64);
        let [tx, ty, tz] = dem.torque[i];
        load.0 = [fx, fy, fz, tx, ty, tz];
    });
}

fn load(model: &str, bodies: &str, wall: &str) -> [f64; 6] {
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
wall_model_fallback = true

[domain]
x_high = 0.04
y_high = 0.04
z_high = 0.04

[neighbor]
bin_size = 0.004

[dem]
{model}

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e7
poisson_ratio = 0.3
restitution = 0.5
friction = 0.9
kn = 2.0e4
kt = 1.0e4
rolling_friction = 0.5
rolling_stiffness = 1.0e-3
rolling_damping = 0.4
twisting_friction = 0.5
twisting_stiffness = 1.0e-3
twisting_damping = 1.0e-7
mdr_yield_stress = 1.0e9
mdr_damping = 0.4

[[clump.definitions]]
name = "dimer"
spheres = [
    {{ offset = [0.0, -{HALF_SPACING}, 0.0], radius = {RADIUS} }},
    {{ offset = [0.0, {HALF_SPACING}, 0.0], radius = {RADIUS} }},
]

{bodies}
{wall}

[run]
steps = 1
dt = 1.0e-7
"#
    )));
    app.add_resource(Input {
        filename: "contact.toml".to_string(),
        output_dir: None,
    });
    app.add_plugins(CommunicationPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(WallPlugin)
        .add_plugins(ClumpPlugin);
    app.add_resource(Load::default());
    app.add_setup_system(lift, ScheduleSetupSet::PostSetup);
    app.add_update_system(set_contact, ParticleSimScheduleSet::PreForce);
    app.add_update_system(
        record.before(dirt_schedule::CLUMP_FORCE_AGGREGATION),
        ParticleSimScheduleSet::PostForce,
    );
    app.prepare();
    app.run();
    let load = app.get_resource_ref::<Load>().unwrap().0;
    load
}

/// Describes every component of `clump` that differs from `single`.
fn differences(name: &str, clump: [f64; 6], single: [f64; 6]) -> Vec<String> {
    let tolerance = f64::max(1.0e-12, 32.0 * Real::EPSILON as f64);
    let scale = |k: usize| {
        single[k / 3 * 3..k / 3 * 3 + 3]
            .iter()
            .map(|x| x.abs())
            .fold(0.0, f64::max)
    };
    assert!(
        scale(0) > 0.0 && scale(3) > 0.0,
        "{name}: no contact: {single:?}"
    );
    (0..6)
        .filter(|&k| (clump[k] - single[k]).abs() > tolerance * scale(k))
        .map(|k| format!("{name}, component {k}: {:e} != {:e}", clump[k], single[k]))
        .collect()
}

#[test]
fn every_contact_damps_a_clump_sphere_with_the_mass_of_its_body() {
    let dir = time_limit::new_dir("dirt_sheet");
    let sheet = dir.join("sheet.stl");
    std::fs::write(&sheet, SHEET).unwrap();
    let failures = failures(&sheet);
    std::fs::remove_dir_all(dir).unwrap();
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn failures(sheet: &Path) -> Vec<String> {
    let mesh = format!("{MESH}{sheet:?}");
    let mut failures = Vec::new();
    for contact in ["hertz", "hooke", "mdr"] {
        for (rolling, twisting, tangential) in [
            ("constant", "constant", "history"),
            ("sds", "sds", "linear_nohistory"),
            ("type_c", "marshall", "mindlin_rescale"),
            ("type_c", "marshall", "mindlin_rescale/force"),
        ] {
            let model = format!(
                "contact_model = \"{contact}\"\nrolling_model = \"{rolling}\"\ntwisting_model = \"{twisting}\"\ntangential_model = \"{tangential}\""
            );
            let pair = |upper, lower| {
                let bodies = body(upper, UPPER, 1.0)
                    + &body(lower, [LOWER[0], LOWER[1], LOWER[2] - DROP], -1.0);
                load(&model, &bodies, "")
            };
            let single = pair(Kind::Single, Kind::Single);
            for (upper, lower) in [
                (Kind::Dimer, Kind::Dimer),
                (Kind::Dimer, Kind::Single),
                (Kind::Single, Kind::Dimer),
            ] {
                let name = format!("{contact}, {rolling}, {tangential}: {upper:?} on {lower:?}");
                failures.extend(differences(&name, pair(upper, lower), single));
            }
            for wall in [PLANE, CYLINDER, SPHERE, REGION, &mesh] {
                let entry = format!("[[wall]]\nmaterial = \"glass\"\n{wall}\n");
                let on_wall = |kind| load(&model, &body(kind, UPPER, 1.0), &entry);
                let name = format!("{contact}, {rolling}: wall {wall:?}");
                failures.extend(differences(
                    &name,
                    on_wall(Kind::Dimer),
                    on_wall(Kind::Single),
                ));
            }
        }
    }
    failures
}
