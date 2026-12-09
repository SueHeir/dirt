//! bench_mesh_wall_mpi — MPI invariance verification for rotating STL mesh walls
//! and per-mesh force/torque reaction telemetry.
//!
//! Runs a rotating flighted drum (two watertight STL meshes: an outer cylinder
//! `drum` with `inside = true` and a diametral lifter blade `flight` with
//! `inside = false`, both rotating about the Z axis) filled with frictional
//! glass spheres under gravity.
//!
//! - `--generate-stl <dir>` generates `drum.stl` and `flight.stl` in `<dir>`.
//! - Otherwise runs the standard DIRT TOML config (`CorePlugins` +
//!   `GranularDefaultPlugins` + `WallPlugin` + `GravityPlugin`) and writes
//!   rank-0's MPI-reduced per-mesh force/torque telemetry to
//!   `<out_dir>/mesh_telemetry.csv`.

use std::fs::{self, File};
use std::io::Write as IoWrite;
use std::path::PathBuf;

use dirt_core::dirt_wall::field_geom::{box_mesh, cylinder_mesh, write_binary_stl};
use dirt_core::prelude::*;

struct TelemetryWriter {
    file: Option<File>,
    every: usize,
}

fn record_mesh_telemetry(
    walls: Res<Walls>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    mut writer: ResMut<TelemetryWriter>,
) {
    if comm.rank() != 0 {
        return;
    }
    let step = run_state.total_cycle;
    if writer.every > 1 && step % writer.every != 0 {
        return;
    }
    let Some(ref mut f) = writer.file else {
        return;
    };
    for mesh in &walls.meshes {
        let name = mesh.name.as_deref().unwrap_or("unnamed");
        let t = mesh.telemetry;
        writeln!(
            f,
            "{step},{:.12e},{name},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{}",
            walls.time,
            t.force[0],
            t.force[1],
            t.force[2],
            t.torque[0],
            t.torque[1],
            t.torque[2],
            t.normal_force_sum,
            t.contact_count
        )
        .expect("write mesh telemetry row");
    }
}

fn generate_stl_assets(dir: &str) {
    fs::create_dir_all(dir).expect("create stl output dir");
    let drum_path = PathBuf::from(dir).join("drum.stl");
    let flight_path = PathBuf::from(dir).join("flight.stl");

    let drum = cylinder_mesh([0.0, 0.0, 0.0], 0.045, 0.030, 64);
    assert!(drum.is_watertight(), "drum mesh must be watertight");
    {
        let mut f = File::create(&drum_path).expect("create drum.stl");
        write_binary_stl(&drum, "bench_mesh_wall_mpi drum", &mut f).expect("write drum.stl");
    }

    let flight = box_mesh([-0.043, -0.0025, -0.028], [0.043, 0.0025, 0.028]);
    assert!(flight.is_watertight(), "flight mesh must be watertight");
    {
        let mut f = File::create(&flight_path).expect("create flight.stl");
        write_binary_stl(&flight, "bench_mesh_wall_mpi flight", &mut f).expect("write flight.stl");
    }
    println!(
        "Generated STL meshes: {} ({} tris), {} ({} tris)",
        drum_path.display(),
        drum.triangle_count(),
        flight_path.display(),
        flight.triangle_count()
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() >= 3 && args[1] == "--generate-stl" {
        generate_stl_assets(&args[2]);
        return;
    }

    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(WallPlugin)
        .add_plugins(GravityPlugin);

    // Determine output directory for telemetry from `[telemetry]` table if present.
    let (out_path, every) = {
        let cfg = app
            .get_resource_ref::<Config>()
            .expect("Config must exist after CorePlugins");
        let path = cfg
            .table
            .get("telemetry")
            .and_then(|v| v.get("file"))
            .and_then(|v| v.as_str())
            .unwrap_or("mesh_telemetry.csv")
            .to_string();
        let every = cfg
            .table
            .get("telemetry")
            .and_then(|v| v.get("every"))
            .and_then(|v| v.as_integer())
            .unwrap_or(10) as usize;
        (path, every)
    };

    let rank = app
        .get_resource_ref::<CommResource>()
        .expect("CommResource must exist")
        .rank();
    let file = if rank == 0 {
        if let Some(parent) = PathBuf::from(&out_path).parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).expect("create telemetry parent dir");
            }
        }
        let mut f = File::create(&out_path).expect("create mesh_telemetry.csv");
        writeln!(
            f,
            "step,time,mesh,fx,fy,fz,tx,ty,tz,normal_force_sum,contact_count"
        )
        .expect("write telemetry header");
        Some(f)
    } else {
        None
    };

    app.add_resource(TelemetryWriter { file, every });
    app.add_update_system(record_mesh_telemetry, ParticleSimScheduleSet::PostForce);
    app.start();
}
