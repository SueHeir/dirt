//! bench_lpbf_recoating — 1:1 metal LPBF powder-bed recoating validation
//! replicating Escano et al. (2018) Sci. Rep. 8:15079 and NIST PST (NIST.AMS.100-56).
//!
//! Primary references:
//! 1. L. I. Escano, N. D. Parab, L. Xiong, Q. Guo, C. Zhao, K. Fezzaa,
//!    W. Everhart, T. Sun & L. Chen, "Revealing particle-scale powder spreading
//!    dynamics in powder-bed-based additive manufacturing process by high-speed
//!    x-ray imaging", Scientific Reports 8, 15079 (2018),
//!    DOI: 10.1038/s41598-018-33376-0.
//!    - 316L stainless steel gas-atomized powders (mean d = 67 um and 23 um)
//!    - Rigid flat-front aluminum wiper blade at v_blade = 11.5 mm/s
//!    - Aluminum substrate (measured mu = 0.25), high-density graphite side walls
//!      (measured mu = 0.18), layer gap 80-160 um, bed width 1 mm, length 5 mm.
//!    - Targets: dynamic angle of repose (36 +/- 2 deg for 67 um; 45 +/- 4 deg
//!      for 23 um), slope surface roughness Ra (38 +/- 11 um, Ra/d = 0.57 for
//!      67 um; 20 +/- 6 um, Ra/d = 0.87 for 23 um), slope surface flow speed
//!      (77 +/- 7 mm/s for 67 um; 50 +/- 14 mm/s for 23 um), and powder cluster /
//!      wavefront speed on the 67 um slope (67 +/- 15 mm/s hard cluster,
//!      73 +/- 23 mm/s soft cluster).
//!
//! 2. J. Whiting, E. Whitenton, A. Das, V. Tondare, J. Fox, M. McGlauflin,
//!    A. Donmez & S. P. Moylan, "Powder Spreading Testbed for Studying the
//!    Powder Spreading Process in Powder Bed Fusion Machines",
//!    NIST AMS 100-56 (Nov. 2023), DOI: 10.6028/NIST.AMS.100-56.
//!    - Section 3: coarse stainless steel feedstock (D50 = 38.4 um), rigid blade
//!      at v_blade = 60 mm/s, 40 um nominal gap over previously spread powder
//!      (and 100 um comparison gap), lab-frame and blade-frame 2D velocity
//!      fields (Figs. 10-11), spread-layer packing density and PSD shift (Sec. 4).

use dirt_core::dirt_atom::DemAtom;
use dirt_core::dirt_wall::WallMotion;
use dirt_core::prelude::*;
use serde::Deserialize;
use std::fs::{self, File};
use std::io::{BufWriter, Write as IoWrite};

#[cfg(test)]
const SETTLING_STAGE: &str = "settling";
const SPREADING_STAGE: &str = "spreading";

/// `[lpbf_recoating]` configuration parameters.
#[derive(Deserialize, Clone)]
#[serde(default)]
struct LpbfRecoatingConfig {
    /// Initial x-position of the front face of the recoater blade (m).
    blade_x_start: f64,
    /// Constant blade spreading speed in +x (m/s).
    blade_speed: f64,
    /// Clear gap height between substrate top and blade bottom (m).
    gap_height: f64,
    /// Streamwise thickness of the rigid recoater blade (m).
    blade_thickness: f64,
    /// C1-smooth fillet radius at the lower leading edge of the blade (m).
    edge_radius: f64,
    /// Substrate top z-coordinate (m).
    z_substrate: f64,
    /// Number of pinned rough-bed particles (0-based tags 0..n_fixed_bed, i.e. the first
    /// n_fixed_bed rows of the particle CSV; 0 = smooth floor).
    n_fixed_bed: u32,
    /// Mean particle diameter (m) for blade-bound scaling and diagnostics.
    d_mean: f64,
    /// Steps between trace samples during the spreading stage.
    sample_interval: usize,
    /// Dump a full particle snapshot every `snapshot_stride` samples (0 = disabled).
    snapshot_stride: usize,
    /// Optional viscous velocity damping factor during the first `settle_damper_steps`
    /// of the settling stage (0.0 = disabled) to settle the initial heap cleanly.
    settle_damper_gamma: f64,
    /// Number of settling steps during which `settle_damper_gamma` is applied.
    settle_damper_steps: usize,
    /// Optional initial horizontal velocity vx (m/s) applied to free particles at step 0
    /// (used for Escano Fig. 8 single-particle boundary friction verification).
    initial_vx: f64,
}

impl Default for LpbfRecoatingConfig {
    fn default() -> Self {
        Self {
            blade_x_start: 0.0006,
            blade_speed: 0.0115,
            gap_height: 0.00012,
            blade_thickness: 0.0004,
            edge_radius: 0.00003,
            z_substrate: 0.0,
            n_fixed_bed: 0,
            d_mean: 6.7e-5,
            sample_interval: 1000,
            snapshot_stride: 10,
            settle_damper_gamma: 0.0,
            settle_damper_steps: 0,
            initial_vx: 0.0,
        }
    }
}

/// Pinned initial positions of fixed rough-bed particles (indexed by 0-based tag).
struct FixedBedState {
    initialized: bool,
    pinned: Vec<[f64; 3]>,
}

impl FixedBedState {
    fn new() -> Self {
        Self {
            initialized: false,
            pinned: Vec::new(),
        }
    }
}

/// Runtime recoating diagnostics and snapshot writer.
struct RecoatingTracker {
    cfg: LpbfRecoatingConfig,
    spread_start_step: usize,
    sample_count: usize,
    snap_count: usize,
    initial_vel_applied: bool,
    trace_rows: Vec<(f64, f64, usize, f64, f64, f64, f64, f64, usize)>,
    snap_writer: Option<BufWriter<File>>,
}

impl RecoatingTracker {
    fn new(cfg: LpbfRecoatingConfig) -> Self {
        Self {
            cfg,
            spread_start_step: 0,
            sample_count: 0,
            snap_count: 0,
            initial_vel_applied: false,
            trace_rows: Vec::new(),
            snap_writer: None,
        }
    }
}

fn main() {
    run(App::new());
}

fn run(mut app: App) {
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(WallPlugin);

    let cfg = {
        let config = app
            .get_resource_ref::<Config>()
            .expect("Config resource must exist");
        config.section::<LpbfRecoatingConfig>("lpbf_recoating")
    };

    app.add_resource(RecoatingTracker::new(cfg));
    app.add_resource(FixedBedState::new());

    // Keep blade bounds synced before wall_contact_force runs.
    app.add_update_system(sync_blade_geometry, ParticleSimScheduleSet::PreForce);

    // Pin rough-bed particles (if any) and apply gentle settling damper if configured.
    app.add_update_system(
        pin_bed_and_settle_damp_forces,
        ParticleSimScheduleSet::PostForce,
    );
    app.add_update_system(
        pin_bed_and_init_kinematics,
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    // Transition from settling to spreading: release front dam, engage blade motion.
    app.add_update_system(
        start_spreading.run_if(on_enter_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    // Record trace and particle snapshots during spreading.
    app.add_update_system(
        record_spreading_diagnostics.run_if(in_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.start();
}

/// Synchronize the moving blade's front plane bounds, bottom plane bounds, and
/// C1 lower-edge cylinder with the current `blade_front` x-position.
fn sync_blade_geometry(mut walls: ResMut<Walls>, tracker: Res<RecoatingTracker>) {
    let mut blade_x: Option<f64> = None;
    for (idx, w) in walls.planes.iter().enumerate() {
        if walls.active[idx] && w.name.as_deref() == Some("blade_front") {
            blade_x = Some(w.point_x);
            break;
        }
    }
    let Some(xb) = blade_x else {
        return;
    };

    let r_edge = tracker.cfg.edge_radius;
    let thick = tracker.cfg.blade_thickness;
    let z_gap = tracker.cfg.z_substrate + tracker.cfg.gap_height;
    let reach = (4.0 * tracker.cfg.d_mean).max(0.00025);

    let walls_ref = &mut *walls;
    for (idx, w) in walls_ref.planes.iter_mut().enumerate() {
        if !walls_ref.active[idx] {
            continue;
        }
        match w.name.as_deref() {
            Some("blade_front") => {
                w.bound_x_low = xb;
                w.bound_x_high = xb + reach;
                w.bound_z_low = z_gap + r_edge;
            }
            Some("blade_bottom") => {
                w.point_z = z_gap;
                w.bound_x_low = xb - thick;
                w.bound_x_high = xb - r_edge;
                w.bound_z_high = z_gap;
                w.bound_z_low = tracker.cfg.z_substrate - reach;
            }
            _ => {}
        }
    }

    for (idx, c) in walls_ref.cylinders.iter_mut().enumerate() {
        if walls_ref.cylinder_active[idx] && c.name.as_deref() == Some("blade_edge") {
            // For axis = 1 (Y), center is [center_x, center_z].
            c.center = [xb - r_edge, z_gap + r_edge];
            c.radius = r_edge;
        }
    }
}

/// Zero forces on pinned rough-bed particles and apply optional settling viscous damping.
fn pin_bed_and_settle_damp_forces(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    run_state: Res<RunState>,
    tracker: Res<RecoatingTracker>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("pin_bed_and_settle_damp_forces");
    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_bed;

    let damp_active = tracker.cfg.settle_damper_gamma > 0.0
        && run_state.total_cycle < tracker.cfg.settle_damper_steps;
    let gamma = tracker.cfg.settle_damper_gamma;

    for i in 0..nlocal {
        if atoms.tag[i] < n_fixed {
            atoms.force[i] = [0.0; 3];
            dem.torque[i] = [0.0; 3];
        } else if damp_active {
            let m = atoms.mass[i] as f64;
            atoms.force[i][0] -= (gamma * m * atoms.vel[i][0] as f64) as Accum;
            atoms.force[i][1] -= (gamma * m * atoms.vel[i][1] as f64) as Accum;
            atoms.force[i][2] -= (gamma * m * atoms.vel[i][2] as f64) as Accum;
        }
    }
}

/// Keep pinned rough-bed particles strictly stationary and apply optional initial_vx once.
fn pin_bed_and_init_kinematics(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut tracker: ResMut<RecoatingTracker>,
    mut bed: ResMut<FixedBedState>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("pin_bed_and_init_kinematics");
    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_bed;

    if !bed.initialized && n_fixed > 0 {
        bed.pinned = vec![[0.0; 3]; n_fixed as usize];
        for i in 0..nlocal {
            let tag = atoms.tag[i];
            if tag < n_fixed {
                bed.pinned[tag as usize] = [
                    atoms.pos[i][0] as f64,
                    atoms.pos[i][1] as f64,
                    atoms.pos[i][2] as f64,
                ];
            }
        }
        bed.initialized = true;
    }

    if n_fixed > 0 {
        for i in 0..nlocal {
            let tag = atoms.tag[i];
            if tag < n_fixed {
                let p = bed.pinned[tag as usize];
                atoms.pos[i][0] = p[0] as Real;
                atoms.pos[i][1] = p[1] as Real;
                atoms.pos[i][2] = p[2] as Real;
                atoms.vel[i] = [0.0; 3];
                dem.omega[i] = [0.0; 3];
            }
        }
    }

    if !tracker.initial_vel_applied && tracker.cfg.initial_vx != 0.0 {
        let vx0 = tracker.cfg.initial_vx as Real;
        for i in 0..nlocal {
            if atoms.tag[i] >= n_fixed {
                atoms.vel[i][0] = vx0;
            }
        }
        tracker.initial_vel_applied = true;
    }
}

/// On entering `"spreading"`: remove the temporary front dam (if present),
/// start moving the recoater blade at `blade_speed`, and open the snapshot writer.
fn start_spreading(
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut walls: ResMut<Walls>,
    mut tracker: ResMut<RecoatingTracker>,
) {
    walls.deactivate_by_name("front_dam");

    let v_blade = tracker.cfg.blade_speed;
    let xb0 = tracker.cfg.blade_x_start;

    let walls_ref = &mut *walls;
    for (idx, w) in walls_ref.planes.iter_mut().enumerate() {
        if !walls_ref.active[idx] {
            continue;
        }
        match w.name.as_deref() {
            Some("blade_front") => {
                w.point_x = xb0;
                w.velocity = [v_blade, 0.0, 0.0];
                w.motion = if v_blade.abs() > 0.0 {
                    WallMotion::ConstantVelocity
                } else {
                    WallMotion::Static
                };
            }
            Some("blade_bottom") => {
                // Keep z fixed (Static) while carrying tangential velocity [v_blade, 0, 0].
                w.velocity = [v_blade, 0.0, 0.0];
                w.motion = WallMotion::Static;
            }
            _ => {}
        }
    }

    tracker.spread_start_step = run_state.total_cycle;

    if comm.rank() == 0 && tracker.cfg.snapshot_stride > 0 {
        let out_dir = input
            .output_dir
            .clone()
            .unwrap_or_else(|| "examples/bench_lpbf_recoating".to_string());
        let data_dir = format!("{}/data", out_dir);
        fs::create_dir_all(&data_dir).ok();
        let snap_path = format!("{}/snapshots.csv", data_dir);
        let file = File::create(&snap_path)
            .unwrap_or_else(|e| panic!("Cannot create {}: {}", snap_path, e));
        let mut writer = BufWriter::new(file);
        writeln!(writer, "snap_id,time,blade_x,tag,x,y,z,vx,vy,vz,r").unwrap();
        tracker.snap_writer = Some(writer);
    }

    if comm.rank() == 0 {
        println!(
            "Step {}: spreading started — v_blade={:.4} m/s ({:.2} mm/s), gap={:.1} um",
            run_state.total_cycle,
            v_blade,
            v_blade * 1e3,
            tracker.cfg.gap_height * 1e6
        );
    }
}

/// Record recoating trace metrics and periodic particle snapshots during spreading.
fn record_spreading_diagnostics(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    walls: Res<Walls>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut tracker: ResMut<RecoatingTracker>,
) {
    let step = run_state.total_cycle;
    let rel_step = step.saturating_sub(tracker.spread_start_step);
    if tracker.cfg.sample_interval == 0 || rel_step % tracker.cfg.sample_interval != 0 {
        return;
    }

    let dem = registry.expect::<DemAtom>("record_spreading_diagnostics");
    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_bed;
    let t = rel_step as f64 * atoms.dt;

    // Read current blade x-position and blade forces.
    let mut blade_x = tracker.cfg.blade_x_start + tracker.cfg.blade_speed * t;
    let mut blade_fx = 0.0;
    let mut blade_fz = 0.0;
    for (idx, w) in walls.planes.iter().enumerate() {
        if !walls.active[idx] {
            continue;
        }
        match w.name.as_deref() {
            Some("blade_front") => {
                blade_x = w.point_x;
                blade_fx += w.force_accumulator;
            }
            Some("blade_bottom") => {
                blade_fz += w.force_accumulator;
            }
            _ => {}
        }
    }

    let mut n_active = 0usize;
    let mut n_behind = 0usize;
    let mut ke = 0.0f64;
    let mut sum_z = 0.0f64;
    let mut max_z = tracker.cfg.z_substrate;

    for i in 0..nlocal {
        if atoms.tag[i] < n_fixed {
            continue;
        }
        n_active += 1;
        let x = atoms.pos[i][0] as f64;
        let z = atoms.pos[i][2] as f64;
        let vx = atoms.vel[i][0] as f64;
        let vy = atoms.vel[i][1] as f64;
        let vz = atoms.vel[i][2] as f64;
        let m = atoms.mass[i] as f64;
        ke += 0.5 * m * (vx * vx + vy * vy + vz * vz);
        sum_z += z;
        if z > max_z {
            max_z = z;
        }
        if x < blade_x - tracker.cfg.blade_thickness {
            n_behind += 1;
        }
    }

    // Each wall force holds the grains of this rank only.
    for value in [&mut blade_fx, &mut blade_fz, &mut ke, &mut sum_z] {
        *value = comm.all_reduce_sum_f64(*value);
    }
    for count in [&mut n_active, &mut n_behind] {
        *count = comm.all_reduce_sum_f64(*count as f64) as usize;
    }
    max_z = -comm.all_reduce_min_f64(-max_z);

    let mean_z = if n_active > 0 {
        sum_z / n_active as f64
    } else {
        0.0
    };

    tracker.trace_rows.push((
        t, blade_x, n_active, ke, mean_z, max_z, blade_fx, blade_fz, n_behind,
    ));

    let take_snap = tracker.cfg.snapshot_stride > 0
        && (tracker.sample_count % tracker.cfg.snapshot_stride == 0);
    tracker.sample_count += 1;

    if take_snap {
        let mut values = Vec::new();
        for i in (0..nlocal).filter(|&i| atoms.tag[i] >= n_fixed) {
            values.push(atoms.tag[i] as f64);
            values.extend(atoms.pos[i].map(|x| x as f64));
            values.extend(atoms.vel[i].map(|v| v as f64));
            values.push(dem.radius[i]);
        }
        if comm.rank() == 0 {
            for rank in 1..comm.size() {
                values.extend(comm.recv_f64(rank));
            }
            write_snapshot(&mut tracker, t, blade_x, &values);
        } else {
            comm.send_f64(0, &values);
        }
    }

    if comm.rank() == 0 {
        if tracker.sample_count % 20 == 1 {
            println!(
                "  [lpbf] t={:.4}s  x_blade={:.3}mm  N={}  behind={}  KE={:.3e}J  max_z={:.3}mm",
                t,
                blade_x * 1e3,
                n_active,
                n_behind,
                ke,
                max_z * 1e3
            );
        }

        write_trace_csv(&tracker, &input);
    }
}

/// Writes one snapshot; `values` holds tag, position, velocity and radius of each grain.
fn write_snapshot(tracker: &mut RecoatingTracker, t: f64, blade_x: f64, values: &[f64]) {
    let snap_id = tracker.snap_count;
    tracker.snap_count += 1;
    let Some(writer) = tracker.snap_writer.as_mut() else {
        return;
    };
    let mut grains: Vec<&[f64]> = values.chunks_exact(8).collect();
    grains.sort_by(|a, b| a[0].total_cmp(&b[0]));
    for grain in grains {
        write!(writer, "{snap_id},{t:.8e},{blade_x:.8e},{}", grain[0]).unwrap();
        for value in &grain[1..] {
            write!(writer, ",{value:.8e}").unwrap();
        }
        writeln!(writer).unwrap();
    }
    writer.flush().unwrap();
}

fn write_trace_csv(tracker: &RecoatingTracker, input: &Input) {
    let out_dir = input
        .output_dir
        .clone()
        .unwrap_or_else(|| "examples/bench_lpbf_recoating".to_string());
    let data_dir = format!("{}/data", out_dir);
    fs::create_dir_all(&data_dir).ok();
    let path = format!("{}/recoating_trace.csv", data_dir);
    let mut f = File::create(&path).unwrap_or_else(|e| panic!("Cannot create {}: {}", path, e));
    writeln!(
        f,
        "time,blade_x,n_active,ke,mean_z,max_z,blade_fx,blade_fz,n_behind_blade"
    )
    .unwrap();
    for (t, xb, n, ke, mz, xz, fx, fz, nb) in &tracker.trace_rows {
        writeln!(
            f,
            "{:.10e},{:.10e},{},{:.10e},{:.10e},{:.10e},{:.10e},{:.10e},{}",
            t, xb, n, ke, mz, xz, fx, fz, nb
        )
        .unwrap();
    }
}

#[cfg(test)]
mod ranks;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_config_has_settling_and_spreading_stages() {
        let config = Config::from_str(include_str!("config.toml"));
        let stages = RunConfig::from_config(&config);
        assert!(stages
            .stages
            .iter()
            .any(|s| s.name.as_deref() == Some(SETTLING_STAGE)));
        assert!(stages
            .stages
            .iter()
            .any(|s| s.name.as_deref() == Some(SPREADING_STAGE)));
    }
}
