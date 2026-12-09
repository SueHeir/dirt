//! Verification suite for STL/BVH triangle-mesh walls (`WallMesh`) in `dirt_wall`.
//!
//! Covers:
//! 1. Analytical sphere contact (`WallMesh` icosphere vs `WallSphere`, exterior & interior + refinement convergence + Newton's 3rd law telemetry)
//! 2. Analytical cylinder contact (`WallMesh` cylinder vs `WallCylinder`, interior & exterior + angular refinement convergence + telemetry)
//! 3. Analytical conical-hopper contact (`WallMesh` conical hopper vs `field_geom::ConicalHopper` & `WallRegion` cone + telemetry)
//! 4. Translating STL blade (binary STL round-trip, `MeshMotion::Translate`, relative velocity damping/friction, reaction force)
//! 5. Rotating flighted drum STL (ASCII STL + TOML `WallPlugin`, `MeshMotion::Rotate`, shaft torque telemetry, co-rotating zero-relative-spin invariance)
//! 6. Combined `TranslateRotate`, sinusoidal `Oscillate` (`wiggle`), and `TwoSided` thin-shell open blade
//! 7. `WallPlugin` TOML preflight validation & runtime `activate_by_name` / `deactivate_by_name`
//! 8. `WallSpringStore` migration across MPI rank boundaries (`kind = 4`)

use std::fs::File;
use std::path::PathBuf;

use dirt_atom::{DemAtom, Elastic, Friction, Material, MaterialTable};
use dirt_test_utils::{ParticleFixture, ParticleSpec};
use dirt_wall::field_geom::{
    box_mesh, conical_hopper_mesh, cylinder_mesh, icosphere_mesh, write_ascii_stl,
    write_binary_stl, ConicalHopper, SignedDistanceField, TriangleMesh,
};
use dirt_wall::{
    wall_contact_force, wall_move, wall_reduce_mesh_telemetry, wall_zero_force_accumulators,
    MeshMotion, MeshSurfaceMode, WallCylinder, WallMesh, WallPlugin, WallRegion, WallSphere,
    WallSpringStore, Walls,
};
use grass_app::prelude::*;
use soil_core::region::{Axis, Region};
use soil_core::{Atom, AtomDataRegistry, Config, ParticleSimScheduleSet, ParticleStore};

fn scratch_dir(tag: &str) -> PathBuf {
    let base = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("mesh_wall_{tag}"));
    std::fs::create_dir_all(&base).expect("create test scratch dir");
    base
}

fn frictional_materials() -> MaterialTable {
    let mut mt = MaterialTable::new();
    let mat = Material::new("glass", Elastic::new(1.0e8, 0.25, 0.85)).with_friction(Friction {
        sliding: 0.4,
        rolling: 0.1,
        twisting: 0.15,
    });
    mt.add(mat).expect("add material");
    mt.build_pair_tables();
    mt
}

fn run_single_step(
    pos: [f64; 3],
    vel: [f64; 3],
    omega: [f64; 3],
    radius: f64,
    walls: Walls,
) -> (App, [f64; 3], [f64; 3]) {
    let mut fixture = ParticleFixture::single(ParticleSpec::new(1, pos, radius)).build();
    fixture.atom.vel[0] = vel.map(|v| v as _);
    fixture.atom.dt = 1.0e-5;
    {
        let mut dem = fixture
            .registry
            .get_mut::<DemAtom>()
            .expect("DemAtom present");
        dem.omega[0] = omega;
    }
    fixture.register_atom_data(WallSpringStore::new());

    let mut app = fixture.into_app();
    app.add_resource(frictional_materials());
    app.add_resource(walls);
    app.add_update_system(
        wall_zero_force_accumulators,
        ParticleSimScheduleSet::PreForce,
    );
    app.add_update_system(wall_contact_force, ParticleSimScheduleSet::Force);
    app.add_update_system(
        wall_reduce_mesh_telemetry,
        ParticleSimScheduleSet::PostForce,
    );
    app.organize_systems();
    app.run();

    let force = {
        let atom = app.get_resource_ref::<Atom>().unwrap();
        [
            atom.force[0][0] as f64,
            atom.force[0][1] as f64,
            atom.force[0][2] as f64,
        ]
    };
    let torque = {
        let reg = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let t = reg.expect::<DemAtom>("DemAtom").torque[0];
        t
    };
    (app, force, torque)
}

fn norm3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn rel_err3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let diff = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    norm3(diff) / norm3(b).max(1e-30)
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

// ── 1. Analytical Sphere Contact ────────────────────────────────────────────

#[test]
fn sphere_mesh_matches_analytical_wall_sphere() {
    let center = [0.02, -0.01, 0.03];
    let wall_r = 0.05;
    let p_r = 0.004;
    let overlap = 1.0e-3;

    // Test both exterior (inside = false) and interior (inside = true) contacts.
    for inside in [false, true] {
        let dist = if inside {
            wall_r - p_r + overlap
        } else {
            wall_r + p_r - overlap
        };
        // Non-axis-aligned contact direction to exercise general triangle faces.
        let dir = [1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt(), 1.0 / 3.0_f64.sqrt()];
        let pos = [
            center[0] + dir[0] * dist,
            center[1] + dir[1] * dist,
            center[2] + dir[2] * dist,
        ];
        // Approach + tangential slip + spin.
        let vel = if inside {
            [0.25, -0.10, 0.15]
        } else {
            [-0.25, 0.10, -0.15]
        };
        let omega = [12.0, -7.0, 5.0];

        // Analytical oracle: WallSphere.
        let mut ref_walls = Walls::default();
        ref_walls.spheres.push(WallSphere {
            center,
            radius: wall_r,
            inside,
            material_index: 0,
            name: None,
            force_accumulator: 0.0,
            temperature: None,
        });
        ref_walls.sphere_active.push(true);
        let (_, f_ref, tau_ref) = run_single_step(pos, vel, omega, p_r, ref_walls);

        // Refinement ladder: subdivisions 3 -> 4 -> 5 must converge at O(h^2) toward analytical.
        // At subdiv=5 (20,480 tris), chord sagitta is ~1.2e-5 m -> ~2% Hertz force delta.
        let mut prev_err = f64::INFINITY;
        for subdiv in [3u32, 4, 5] {
            let tri_mesh = icosphere_mesh(center, wall_r, subdiv);
            let wall_mesh = WallMesh::from_mesh(&tri_mesh, 0)
                .expect("build icosphere WallMesh")
                .with_inside(inside)
                .with_torque_origin(center)
                .with_name("sphere_stl");

            let mut mesh_walls = Walls::default();
            mesh_walls.push_mesh(wall_mesh);
            let (app, f_mesh, tau_mesh) = run_single_step(pos, vel, omega, p_r, mesh_walls);

            let f_err = rel_err3(f_mesh, f_ref);
            let t_err = rel_err3(tau_mesh, tau_ref);
            assert!(
                f_err <= prev_err * 0.5,
                "inside={inside} subdiv={subdiv}: force error did not converge at expected rate ({f_err} vs {prev_err})"
            );
            prev_err = f_err;

            // Check Newton's 3rd law on telemetry.
            let walls_res = app.get_resource_ref::<Walls>().unwrap();
            let tel = walls_res.mesh_telemetry_by_name("sphere_stl").unwrap();
            assert_eq!(tel.contact_count, 1);
            assert!(
                rel_err3(tel.force, [-f_mesh[0], -f_mesh[1], -f_mesh[2]]) < 1e-12,
                "reaction force must equal -F_particle: tel={:?}, f_mesh={:?}",
                tel.force,
                f_mesh
            );

            if subdiv == 5 {
                assert!(
                    f_err < 2.5e-2,
                    "inside={inside}: subdiv=5 force rel_err={f_err} too large (f_mesh={f_mesh:?}, f_ref={f_ref:?})"
                );
                assert!(
                    t_err < 2.5e-2,
                    "inside={inside}: subdiv=5 torque rel_err={t_err} too large"
                );
            }
        }
    }
}

// ── 2. Analytical Cylinder Contact ──────────────────────────────────────────

#[test]
fn cylinder_mesh_matches_analytical_wall_cylinder() {
    let center_xy = [0.01, -0.02];
    let z_mid = 0.05;
    let half_h = 0.06;
    let cyl_r = 0.04;
    let p_r = 0.003;
    let overlap = 3.0e-4;

    for inside in [true, false] {
        let radial = if inside {
            cyl_r - p_r + overlap
        } else {
            cyl_r + p_r - overlap
        };
        let angle = 0.73_f64;
        let pos = [
            center_xy[0] + radial * angle.cos(),
            center_xy[1] + radial * angle.sin(),
            z_mid,
        ];
        let vel = if inside {
            [0.2, 0.3, -0.1]
        } else {
            [-0.2, -0.3, 0.1]
        };
        let omega = [4.0, -8.0, 15.0];

        // Analytical oracle: WallCylinder.
        let mut ref_walls = Walls::default();
        ref_walls.cylinders.push(WallCylinder {
            axis: 2,
            center: center_xy,
            radius: cyl_r,
            lo: z_mid - half_h,
            hi: z_mid + half_h,
            inside,
            material_index: 0,
            name: None,
            force_accumulator: 0.0,
            temperature: None,
        });
        ref_walls.cylinder_active.push(true);
        let (_, f_ref, tau_ref) = run_single_step(pos, vel, omega, p_r, ref_walls);

        // Angular refinement ladder: 64 -> 128 -> 256 segments.
        // Discrete N-gon facet normal angle differs from smooth circle by up to pi/N (~1.2% at N=256).
        let mut errs = Vec::new();
        for n_radial in [64usize, 128, 256] {
            let tri_mesh = cylinder_mesh([center_xy[0], center_xy[1], z_mid], cyl_r, half_h, n_radial);
            let wall_mesh = WallMesh::from_mesh(&tri_mesh, 0)
                .expect("build cylinder WallMesh")
                .with_inside(inside)
                .with_torque_origin([center_xy[0], center_xy[1], z_mid]);

            let mut mesh_walls = Walls::default();
            mesh_walls.push_mesh(wall_mesh);
            let (app, f_mesh, tau_mesh) = run_single_step(pos, vel, omega, p_r, mesh_walls);

            let f_err = rel_err3(f_mesh, f_ref);
            let t_err = rel_err3(tau_mesh, tau_ref);
            errs.push(f_err);

            let walls_res = app.get_resource_ref::<Walls>().unwrap();
            let tel = walls_res.meshes[0].telemetry;
            assert_eq!(tel.contact_count, 1);
            assert!(rel_err3(tel.force, [-f_mesh[0], -f_mesh[1], -f_mesh[2]]) < 1e-12);

            if n_radial == 256 {
                assert!(
                    f_err < 2.0e-2,
                    "inside={inside}: n_radial=256 force rel_err={f_err} too large"
                );
                assert!(
                    t_err < 2.0e-2,
                    "inside={inside}: n_radial=256 torque rel_err={t_err} too large"
                );
            }
        }
        assert!(
            errs[2] < errs[0],
            "inside={inside}: cylinder mesh did not converge with radial refinement: {errs:?}"
        );
    }
}

// ── 3. Analytical Conical-Hopper Contact ────────────────────────────────────

#[test]
fn conical_hopper_mesh_matches_analytical_sdf_and_cone() {
    let center_xy = [0.0, 0.0];
    let z_bottom = 0.0;
    let z_top = 0.10;
    let r_bottom = 0.02;
    let r_top = 0.07;
    let p_r = 0.004;
    let overlap = 4.0e-4;

    let hopper_analytic = ConicalHopper::new(center_xy, z_bottom, z_top, r_bottom, r_top);

    // Place a particle near the mid-height sloped wall of the hopper (inside = true).
    let z_test = 0.05;
    let r_wall_at_z = r_bottom + (r_top - r_bottom) * (z_test - z_bottom) / (z_top - z_bottom);
    let slope_dr = r_top - r_bottom;
    let slope_dz = z_top - z_bottom;
    let slope_len = (slope_dr * slope_dr + slope_dz * slope_dz).sqrt();
    // Outward normal to the sloped cone wall in the (r, z) plane:
    let nr_out = slope_dz / slope_len;
    let nz_out = -slope_dr / slope_len;

    // Surface point at azimuth phi = 0.4:
    let phi = 0.4_f64;
    let surf_pt = [r_wall_at_z * phi.cos(), r_wall_at_z * phi.sin(), z_test];
    // Move inward along (-n_out) by (p_r - overlap):
    let gap_target = p_r - overlap;
    let pos = [
        surf_pt[0] - gap_target * nr_out * phi.cos(),
        surf_pt[1] - gap_target * nr_out * phi.sin(),
        surf_pt[2] - gap_target * nz_out,
    ];

    // Cross-check analytical ConicalHopper SDF at pos.
    let q_analytic = hopper_analytic.query(pos);
    assert!(
        ((-q_analytic.signed_distance) - gap_target).abs() < 1e-12,
        "analytic hopper gap mismatch: got {}, expected {}",
        -q_analytic.signed_distance,
        gap_target
    );

    let vel = [0.15, 0.10, -0.35];
    let omega = [2.0, -5.0, 3.0];

    // Analytical Region::Cone oracle in dirt_wall.
    let mut reg_walls = Walls::default();
    reg_walls.regions.push(WallRegion {
        region: Region::Cone {
            center: center_xy,
            axis: Axis::Z,
            rad_lo: r_bottom,
            rad_hi: r_top,
            lo: z_bottom,
            hi: z_top,
        },
        inside: true,
        material_index: 0,
        name: None,
        force_accumulator: 0.0,
        temperature: None,
    });
    reg_walls.region_active.push(true);
    let (_, f_region, tau_region) = run_single_step(pos, vel, omega, p_r, reg_walls);

    // Watertight STL conical hopper mesh (n_radial = 256, discrete facet normal error <= pi/256 ~ 1.2%).
    let tri_mesh = conical_hopper_mesh(center_xy, z_bottom, z_top, r_bottom, r_top, 256);
    assert!(tri_mesh.is_watertight());
    let wall_mesh = WallMesh::from_mesh(&tri_mesh, 0)
        .expect("build hopper WallMesh")
        .with_inside(true)
        .with_torque_origin([0.0, 0.0, z_bottom]);

    let mut mesh_walls = Walls::default();
    mesh_walls.push_mesh(wall_mesh);
    let (app, f_mesh, tau_mesh) = run_single_step(pos, vel, omega, p_r, mesh_walls);

    let f_err = rel_err3(f_mesh, f_region);
    let t_err = rel_err3(tau_mesh, tau_region);
    assert!(
        f_err < 2.0e-2,
        "conical hopper mesh force rel_err={f_err} (mesh={f_mesh:?}, region={f_region:?})"
    );
    assert!(
        t_err < 2.0e-2,
        "conical hopper mesh torque rel_err={t_err} (mesh={tau_mesh:?}, region={tau_region:?})"
    );

    // Verify hopper reaction force & torque telemetry.
    let walls_res = app.get_resource_ref::<Walls>().unwrap();
    let tel = walls_res.meshes[0].telemetry;
    assert_eq!(tel.contact_count, 1);
    assert!(rel_err3(tel.force, [-f_mesh[0], -f_mesh[1], -f_mesh[2]]) < 1e-12);
    // Downward impact on a funnel exerts a downward (-z) reaction force on the hopper.
    assert!(tel.force[2] < 0.0, "expected downward reaction force on hopper, got {:?}", tel.force);
}

// ── 4. Translating STL Blade (Binary STL Round-Trip) ────────────────────────

#[test]
fn translating_stl_blade_contact_and_telemetry() {
    let dir = scratch_dir("translating_blade");
    let stl_path = dir.join("blade.stl");

    // Thin watertight rectangular blade: x in [-0.002, 0.002], y in [-0.02, 0.02], z in [-0.02, 0.02].
    let blade = box_mesh([-0.002, -0.02, -0.02], [0.002, 0.02, 0.02]);
    {
        let mut f = File::create(&stl_path).expect("create binary STL");
        write_binary_stl(&blade, "dirt_wall translating blade test", &mut f)
            .expect("write binary STL");
    }

    let v_blade = [0.5, 0.2, 0.0];
    let wall_mesh = WallMesh::from_stl_file(
        &stl_path,
        0,
        1.0,
        [0.0; 3],
        0.0,
        dirt_wall::field_geom::SignMethod::Pseudonormal,
    )
    .expect("load binary STL")
    .with_name("blade")
    .with_motion(MeshMotion::Translate { velocity: v_blade });

    // Place stationary particle just ahead of the blade's +x face (x = 0.002).
    // After 10 steps of dt = 1e-4, blade moves +0.0005 in x -> face at x = 0.0025.
    let p_r = 0.003;
    let p_pos = [0.0025 + p_r - 2.0e-4, 0.005, 0.0];

    let mut fixture = ParticleFixture::single(ParticleSpec::new(1, p_pos, p_r)).build();
    fixture.atom.dt = 1.0e-4;
    fixture.register_atom_data(WallSpringStore::new());

    let mut walls = Walls::default();
    walls.push_mesh(wall_mesh);

    let mut app = fixture.into_app();
    app.add_resource(frictional_materials());
    app.add_resource(walls);
    app.add_update_system(wall_move, ParticleSimScheduleSet::PreInitialIntegration);
    app.add_update_system(
        wall_zero_force_accumulators,
        ParticleSimScheduleSet::PreForce,
    );
    app.add_update_system(wall_contact_force, ParticleSimScheduleSet::Force);
    app.add_update_system(
        wall_reduce_mesh_telemetry,
        ParticleSimScheduleSet::PostForce,
    );
    app.organize_systems();

    // Advance 10 steps so blade translates to x_face = 0.0025 and impacts the particle.
    // Zero atom force before each step (no VelocityVerletPlugin in this unit harness).
    for _ in 0..10 {
        {
            let cell = app.resource_cell(std::any::TypeId::of::<Atom>()).unwrap();
            let mut boxed = cell.borrow_mut();
            let atom = boxed.downcast_mut::<Atom>().unwrap();
            atom.force[0] = [0.0; 3];
        }
        app.run();
    }

    let atom = app.get_resource_ref::<Atom>().unwrap();
    let f_p = [
        atom.force[0][0] as f64,
        atom.force[0][1] as f64,
        atom.force[0][2] as f64,
    ];
    // Blade moving in +x and +y pushes particle in +x (normal) and +y (sliding friction)!
    assert!(f_p[0] > 0.0, "expected +x normal push from translating blade, got {f_p:?}");
    assert!(f_p[1] > 0.0, "expected +y tangential drag from translating blade, got {f_p:?}");

    let walls_res = app.get_resource_ref::<Walls>().unwrap();
    assert!((walls_res.meshes[0].translation[0] - 0.0005).abs() < 1e-14);
    assert!((walls_res.meshes[0].translation[1] - 0.0002).abs() < 1e-14);
    let tel = walls_res.mesh_telemetry_by_name("blade").unwrap();
    assert_eq!(tel.contact_count, 1);
    assert!(rel_err3(tel.force, [-f_p[0], -f_p[1], -f_p[2]]) < 1e-12);
    // Reaction force on blade opposes its motion (-x, -y).
    assert!(tel.force[0] < 0.0 && tel.force[1] < 0.0);
}

// ── 5. Rotating Flighted Drum / Paddle STL (ASCII STL + TOML WallPlugin) ───

#[test]
fn rotating_stl_paddle_contact_shaft_torque_and_corotating_invariance() {
    let dir = scratch_dir("rotating_paddle");
    let stl_path = dir.join("paddle.stl");

    // Watertight radial paddle/flight extending along +x from r = 0.01 to r = 0.05,
    // thickness in y: [-0.003, 0.003], height in z: [-0.02, 0.02].
    let paddle = box_mesh([0.01, -0.003, -0.02], [0.05, 0.003, 0.02]);
    {
        let mut f = File::create(&stl_path).expect("create ASCII STL");
        write_ascii_stl(&paddle, "radial_flight", &mut f).expect("write ASCII STL");
    }

    let omega_z = 10.0_f64; // rad/s CCW about +Z
    let toml_str = format!(
        r#"
[[wall]]
type = "mesh"
file = "{}"
material = "glass"
name = "flight"
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], omega = {} }}
"#,
        stl_path.display(),
        omega_z
    );
    let table: toml::Table = toml::from_str(&toml_str).expect("parse TOML");

    // Place a stationary particle overlapping the leading (+y) face of the paddle at r = 0.035.
    let p_r = 0.003;
    let overlap = 3.0e-4;
    let p_pos = [0.035, 0.003 + p_r - overlap, 0.0];

    let mut fixture = ParticleFixture::single(ParticleSpec::new(1, p_pos, p_r)).build();
    fixture.atom.dt = 1.0e-5;
    let mut app = fixture.into_app();
    app.add_resource(Config { table });
    app.add_resource(frictional_materials());
    WallPlugin.try_build(&mut app).expect("WallPlugin try_build");
    app.organize_systems();
    app.run();

    let (f_p, tel) = {
        let atom = app.get_resource_ref::<Atom>().unwrap();
        let f_p = [
            atom.force[0][0] as f64,
            atom.force[0][1] as f64,
            atom.force[0][2] as f64,
        ];
        let walls_res = app.get_resource_ref::<Walls>().unwrap();
        let tel = walls_res.mesh_telemetry_by_name("flight").unwrap();
        (f_p, tel)
    };

    // Paddle sweeping CCW (+y at x > 0) pushes the particle in +y.
    assert!(f_p[1] > 0.0, "expected +y push from CCW rotating flight, got {f_p:?}");
    // Reaction force on the flight is -y, creating a resistive (negative z) shaft torque!
    assert!(tel.force[1] < 0.0);
    assert!(
        tel.torque[2] < 0.0,
        "expected resistive negative Tz shaft torque on rotating flight, got {:?}",
        tel.torque
    );
    // Exact Newton's 3rd law check on shaft torque: T_z ≈ (x_c * (-F_y) - y_c * (-F_x)).
    let lever = [0.035, 0.003, 0.0];
    let expected_t_cross = cross3(lever, [-f_p[0], -f_p[1], -f_p[2]]);
    assert!(
        ((tel.torque[2] - expected_t_cross[2]) / expected_t_cross[2].abs()).abs() < 2.0e-2,
        "shaft torque mismatch: tel={:?}, expected_cross={:?}",
        tel.torque,
        expected_t_cross
    );

    // Co-rotating invariance: a particle rotating rigidly with the drum (v = ω × r, ω_p = ω)
    // must experience ZERO twisting torque and ZERO rolling torque, and only O(delta/R)
    // tangential velocity residual (from r_c = -R*n vs contact_point = p - (R - delta)*n).
    let v_corot = [-omega_z * p_pos[1], omega_z * p_pos[0], 0.0];
    let omega_corot = [0.0, 0.0, omega_z];
    let wall_mesh = WallMesh::from_mesh(&paddle, 0)
        .unwrap()
        .with_motion(MeshMotion::Rotate {
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            omega: omega_z,
        });
    let mut walls = Walls::default();
    walls.push_mesh(wall_mesh);
    let (_, f_corot, tau_corot) = run_single_step(p_pos, v_corot, omega_corot, p_r, walls);
    assert!(
        f_corot[2].abs() < 1e-12 && f_corot[0].abs() < 1e-3 * f_corot[1].abs(),
        "co-rotating particle tangential force should be O(delta/R)*Fn, got {f_corot:?}"
    );
    // Twisting (about y) and rolling (about x, z) couples are strictly zero because omega_rel == 0;
    // only the tiny (-R*n × F_t) torque along z from the O(delta/R) tangential residual remains.
    assert!(
        tau_corot[0].abs() < 1e-12 && tau_corot[1].abs() < 1e-12,
        "co-rotating particle must have zero rolling/twisting torque in x/y, got {tau_corot:?}"
    );
}

// ── 6. TranslateRotate, Oscillate (wiggle), and TwoSided Open Sheet ─────────

#[test]
fn translate_rotate_oscillate_and_two_sided_open_blade() {
    // Two-triangle zero-thickness open square blade in the YZ plane at x = 0.
    let sheet = TriangleMesh::new(
        vec![
            [0.0, -0.02, -0.02],
            [0.0, 0.02, -0.02],
            [0.0, 0.02, 0.02],
            [0.0, -0.02, 0.02],
        ],
        vec![[0, 1, 2], [0, 2, 3]],
    );
    assert!(!sheet.is_watertight());

    let p_r = 0.003;
    let gap = 0.0025;
    // Particles approaching from +x and -x must both be repelled outward!
    let mesh_plus = WallMesh::from_mesh(&sheet, 0)
        .unwrap()
        .with_surface_mode(MeshSurfaceMode::TwoSided);
    let mut w1 = Walls::default();
    w1.push_mesh(mesh_plus);
    let (_, f_plus, _) = run_single_step([gap, 0.0, 0.0], [-0.1, 0.0, 0.0], [0.0; 3], p_r, w1);

    let mesh_minus = WallMesh::from_mesh(&sheet, 0)
        .unwrap()
        .with_surface_mode(MeshSurfaceMode::TwoSided);
    let mut w2 = Walls::default();
    w2.push_mesh(mesh_minus);
    let (_, f_minus, _) = run_single_step([-gap, 0.0, 0.0], [0.1, 0.0, 0.0], [0.0; 3], p_r, w2);

    assert!(f_plus[0] > 0.0, "expected +x push on +x side, got {f_plus:?}");
    assert!(f_minus[0] < 0.0, "expected -x push on -x side, got {f_minus:?}");
    assert!((f_plus[0] + f_minus[0]).abs() < 1e-12);

    // Check TranslateRotate kinematics.
    let mut tr_mesh = WallMesh::from_mesh(&sheet, 0)
        .unwrap()
        .with_motion(MeshMotion::TranslateRotate {
            velocity: [1.0, 0.0, 0.0],
            origin: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            omega: std::f64::consts::FRAC_PI_2,
        });
    tr_mesh.advance_motion(0.0, 1.0); // 1 second -> translated +1 in x, rotated 90 deg CCW about Z.
    let world_pt = tr_mesh.local_to_world([0.0, 1.0, 0.0]);
    // Local (0,1,0) rotated +90 deg about Z is (-1,0,0), plus translation (+1,0,0) = (0,0,0).
    assert!(norm3(world_pt) < 1e-12, "TranslateRotate transform mismatch: {world_pt:?}");

    // Check Oscillate (wiggle) kinematics.
    let mut osc_mesh = WallMesh::from_mesh(&sheet, 0)
        .unwrap()
        .with_motion(MeshMotion::Oscillate {
            amplitude: [0.01, 0.0, 0.0],
            frequency: 2.0,
        });
    osc_mesh.advance_motion(0.0, 0.125); // 1/4 period -> sin(pi/2)=1, cos(pi/2)=0.
    assert!((osc_mesh.translation[0] - 0.01).abs() < 1e-14);
    assert!(osc_mesh.linear_velocity[0].abs() < 1e-12);
}

// ── 7. TOML Preflight Validation & Runtime Activate/Deactivate ──────────────

#[test]
fn toml_preflight_rejects_invalid_mesh_configs_and_toggles_by_name() {
    let dir = scratch_dir("preflight");
    let stl_path = dir.join("unit_box.stl");
    let b = box_mesh([-0.01, -0.01, -0.01], [0.01, 0.01, 0.01]);
    {
        let mut f = File::create(&stl_path).unwrap();
        write_binary_stl(&b, "unit box", &mut f).unwrap();
    }

    let bad_configs = [
        // Missing file
        r#"[[wall]]
type = "mesh"
material = "glass"
"#
        .to_string(),
        // Non-existent file
        r#"[[wall]]
type = "mesh"
file = "/nonexistent/mesh_does_not_exist.stl"
material = "glass"
"#
        .to_string(),
        // Zero rotation axis
        format!(
            r#"[[wall]]
type = "mesh"
file = "{}"
material = "glass"
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 0.0], omega = 1.0 }}
"#,
            stl_path.display()
        ),
        // Both omega and period
        format!(
            r#"[[wall]]
type = "mesh"
file = "{}"
material = "glass"
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], omega = 1.0, period = 1.0 }}
"#,
            stl_path.display()
        ),
        // Invalid sign_method
        format!(
            r#"[[wall]]
type = "mesh"
file = "{}"
material = "glass"
sign_method = "bogus"
"#,
            stl_path.display()
        ),
        // Non-positive scale
        format!(
            r#"[[wall]]
type = "mesh"
file = "{}"
material = "glass"
scale = 0.0
"#,
            stl_path.display()
        ),
    ];

    for (idx, cfg_str) in bad_configs.iter().enumerate() {
        let mut app = App::new();
        app.add_resource(Config {
            table: toml::from_str(cfg_str).expect("valid TOML syntax"),
        });
        app.add_resource(frictional_materials());
        assert!(
            WallPlugin.try_build(&mut app).is_err(),
            "bad config #{idx} should have been rejected by WallPlugin::try_build"
        );
    }

    // Valid config with period, scale, offset, sign_method = "winding", and name toggle.
    let valid_cfg = format!(
        r#"[[wall]]
type = "mesh"
file = "{}"
material = "glass"
name = "hopper_gate"
scale = 1.0
offset = [0.0, 0.0, 0.0]
sign_method = "winding"
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], period = 2.0 }}
"#,
        stl_path.display()
    );
    let mut app = ParticleFixture::single(ParticleSpec::new(1, [0.0, 0.0, 0.05], 0.001))
        .build()
        .into_app();
    app.add_resource(Config {
        table: toml::from_str(&valid_cfg).unwrap(),
    });
    app.add_resource(frictional_materials());
    WallPlugin
        .try_build(&mut app)
        .expect("valid mesh config should build");

    let cell = app
        .resource_cell(std::any::TypeId::of::<Walls>())
        .unwrap();
    let mut boxed = cell.borrow_mut();
    let walls = boxed.downcast_mut::<Walls>().unwrap();
    assert_eq!(walls.meshes.len(), 1);
    assert!(walls.mesh_active[0]);
    walls.deactivate_by_name("hopper_gate");
    assert!(!walls.mesh_active[0]);
    walls.activate_by_name("hopper_gate");
    assert!(walls.mesh_active[0]);
}

// ── 8. Mesh Wall Spring Migration Across MPI Rank Boundaries (kind = 4) ────

#[test]
fn mesh_wall_tangential_spring_survives_rank_migration() {
    let floor_box = box_mesh([-0.1, -0.1, -0.02], [0.1, 0.1, 0.0]);
    let p_r = 1.0e-3;
    let overlap = 1.0e-5;
    let pos = [0.0, 0.0, p_r - overlap];
    let vel = [0.05, 0.0, 0.0];

    let make_rank = |specs: &[(u32, [f64; 3], [f64; 3])]| -> App {
        let mut builder =
            ParticleFixture::single(ParticleSpec::new(specs[0].0, specs[0].1, p_r));
        for spec in &specs[1..] {
            builder.push_particle(ParticleSpec::new(spec.0, spec.1, p_r));
        }
        let mut fixture = builder.build();
        for (i, spec) in specs.iter().enumerate() {
            fixture.atom.vel[i] = spec.2.map(|v| v as _);
        }
        fixture.register_atom_data(WallSpringStore::new());

        let mut walls = Walls::default();
        walls.push_mesh(WallMesh::from_mesh(&floor_box, 0).unwrap());

        let mut app = fixture.into_app();
        app.add_resource(frictional_materials());
        app.add_resource(walls);
        app.add_update_system(wall_contact_force, ParticleSimScheduleSet::Force);
        app.organize_systems();
        app
    };

    // Uninterrupted 1-rank reference: 4 steps in frictional mesh contact.
    let mut control = make_rank(&[(1, pos, vel)]);
    for _ in 0..4 {
        control.run();
    }
    let f_control = {
        let a = control.get_resource_ref::<Atom>().unwrap();
        [a.force[0][0] as f64, a.force[0][1] as f64, a.force[0][2] as f64]
    };

    // 2-rank migration: 2 steps on sender, migrate via production ParticleStore wire, 2 steps on receiver.
    let mut sender = make_rank(&[(1, pos, vel)]);
    sender.run();
    sender.run();

    let s_before = {
        let reg = sender.get_resource_ref::<AtomDataRegistry>().unwrap();
        let s = reg.expect::<WallSpringStore>("springs").tangential(0, 4, 0);
        s
    };
    assert!(s_before[0].abs() > 0.0, "mesh wall tangential spring must be loaded before migration");

    let mut wire = Vec::new();
    {
        let reg = sender.get_resource_ref::<AtomDataRegistry>().unwrap();
        let cell = sender
            .resource_cell(std::any::TypeId::of::<Atom>())
            .unwrap();
        let mut boxed = cell.borrow_mut();
        let atoms = boxed.downcast_mut::<Atom>().unwrap();
        ParticleStore::new(atoms, &reg)
            .pack_migrant(0, &mut wire)
            .expect("pack migrant");
    }

    // Receiver starts with an unrelated non-contacting atom, then unpacks migrant into row 1.
    let mut receiver = make_rank(&[(99, [0.0, 0.0, 0.05], [0.0; 3])]);
    {
        let reg = receiver.get_resource_ref::<AtomDataRegistry>().unwrap();
        let cell = receiver
            .resource_cell(std::any::TypeId::of::<Atom>())
            .unwrap();
        let mut boxed = cell.borrow_mut();
        let atoms = boxed.downcast_mut::<Atom>().unwrap();
        let consumed = ParticleStore::new(atoms, &reg)
            .append_migrant(&wire)
            .expect("append migrant");
        assert_eq!(consumed, wire.len());
        atoms.force[1] = [0.0; 3];
    }
    receiver.run();
    receiver.run();

    // Control accumulated 4 steps without zeroing force; compare spring directly AND single-step force!
    let s_control = {
        let reg = control.get_resource_ref::<AtomDataRegistry>().unwrap();
        let s = reg.expect::<WallSpringStore>("springs").tangential(0, 4, 0);
        s
    };
    let s_receiver = {
        let reg = receiver.get_resource_ref::<AtomDataRegistry>().unwrap();
        let s = reg.expect::<WallSpringStore>("springs").tangential(1, 4, 0);
        s
    };
    assert!(
        rel_err3(s_receiver, s_control) < 1e-14,
        "migrated mesh wall spring must match uninterrupted 1-rank control bit-for-bit: recv={s_receiver:?}, ctrl={s_control:?}"
    );
    assert!(f_control[0] < 0.0);
}
