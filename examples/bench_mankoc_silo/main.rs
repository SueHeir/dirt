//! bench_mankoc_silo — 1:1 replication of Mankoc et al. (2007) flat-bottom silo
//! discharge and Beverloo / Mankoc scaling across orifice ratios D0/dp = 1.5..100.
//!
//! Reference: C. Mankoc, A. Janda, R. Arévalo, J. M. Pastor, I. Zuriguel,
//! A. Garcimartín & D. Maza, "The flow rate of granular materials through an
//! orifice", Granular Matter 9(6):407-414 (2007), arXiv:0707.4550.
//!
//! Geometry: 2D monolayer flat-bottom silo of width L with a central bottom
//! orifice of width D0 flanked by two C1-continuous fixed orifice-lip spheres
//! (tags 1 and 2) so the clear opening is exact D0 and geometric exclusion is
//! exact D0 - dp (k = 1). A removable blocker wall seals the orifice during
//! settling; on entering the "flowing" stage the blocker is removed, exiting
//! grains are counted at z = orifice_z and optionally recirculated to the top
//! free surface to maintain constant Janssen bed height (Mankoc Section II.C).
//! For small orifices (R < Rc ~ 5), stalls/jams are detected and unjammed via
//! a localized upward pulse (numerical analog of Mankoc's compressed-air jet),
//! recording both total time and active flowing time so avalanche flow rates
//! match Mankoc Section II.A-B.

use dirt_core::dirt_atom::DemAtom;
use dirt_core::prelude::*;
use serde::Deserialize;
use std::collections::HashSet;
use std::fs;
use std::io::Write as IoWrite;

const FLOWING_STAGE: &str = "flowing";

/// `[mankoc_silo]` configuration parameters.
#[derive(Deserialize, Clone)]
#[serde(default)]
struct MankocSiloConfig {
    /// z-height where exiting grains are counted (typically z_floor - 0.5*dp).
    orifice_z: f64,
    /// z-height below which grains are recirculated to the top of the bed.
    recirculate_z: f64,
    /// Whether to recirculate exiting grains to maintain constant bed height.
    recirculate: bool,
    /// Silo width L (m).
    silo_width: f64,
    /// Orifice width D0 (m).
    orifice_width: f64,
    /// Grain diameter dp (m).
    dp: f64,
    /// Flat-bottom floor z-height (m).
    z_floor: f64,
    /// Fixed y-plane coordinate for the 2D monolayer constraint (m).
    y_plane: f64,
    /// Sampling interval (steps) for CSV output.
    sample_interval: usize,
    /// Consecutive steps with zero crossings before declaring a jam and pulsing
    /// the arch zone (0 disables unjamming).
    unjam_stall_steps: usize,
    /// Upward velocity pulse (m/s) applied in the arch zone on unjamming.
    unjam_vz: f64,
    /// Number of fixed floor grains (tags 1..=n_fixed_floor) forming the rough
    /// flat bottom (Mankoc et al. 2007 Section II.C).
    n_fixed_floor: u32,
    /// Stop early once this many grains have discharged (0 = run full stage).
    target_discharged: usize,
}

impl Default for MankocSiloConfig {
    fn default() -> Self {
        Self {
            orifice_z: 0.05,
            recirculate_z: 0.036,
            recirculate: true,
            silo_width: 0.20,
            orifice_width: 0.04,
            dp: 0.004,
            z_floor: 0.05,
            y_plane: 0.002,
            sample_interval: 1000,
            unjam_stall_steps: 0,
            unjam_vz: 0.35,
            n_fixed_floor: 40,
            target_discharged: 0,
        }
    }
}

/// Pinned initial positions of the fixed flat-bottom floor grains (indexed by tag - 1).
struct FloorState {
    initialized: bool,
    pinned: Vec<[f64; 3]>,
}

impl FloorState {
    fn new() -> Self {
        Self {
            initialized: false,
            pinned: Vec::new(),
        }
    }
}

/// Discharge, recirculation, and avalanche/jamming state.
struct SiloTracker {
    cfg: MankocSiloConfig,
    flow_start_step: usize,
    below_orifice: HashSet<u32>,
    total_count: usize,
    total_mass: f64,
    jam_count: usize,
    steps_since_crossing: usize,
    active_steps: usize,
    x_cursor: f64,
    z_cursor: f64,
    /// (elapsed_time, active_time, cumulative_count, cumulative_mass, jam_count)
    rows: Vec<(f64, f64, usize, f64, usize)>,
}

impl SiloTracker {
    fn new(cfg: MankocSiloConfig) -> Self {
        let x_cursor = 1.5 * cfg.dp;
        Self {
            cfg,
            flow_start_step: 0,
            below_orifice: HashSet::new(),
            total_count: 0,
            total_mass: 0.0,
            jam_count: 0,
            steps_since_crossing: 0,
            active_steps: 0,
            x_cursor,
            z_cursor: 0.0,
            rows: Vec::new(),
        }
    }
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(WallPlugin);

    let cfg = {
        let config = app
            .get_resource_ref::<Config>()
            .expect("Config resource must exist");
        config.section::<MankocSiloConfig>("mankoc_silo")
    };

    app.add_resource(SiloTracker::new(cfg));
    app.add_resource(FloorState::new());

    app.add_update_system(
        pin_floor_and_2d_forces,
        ParticleSimScheduleSet::PostForce,
    );
    app.add_update_system(
        pin_floor_and_2d_kinematics,
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.add_update_system(
        open_orifice.run_if(on_enter_stage(FLOWING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    app.add_update_system(
        track_discharge_and_recirculate.run_if(in_stage(FLOWING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.start();
}

/// Zero out-of-plane forces/torques (exact 2D monolayer) and pin fixed floor grains.
fn pin_floor_and_2d_forces(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    tracker: Res<SiloTracker>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("pin_floor_and_2d_forces");
    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_floor;

    for i in 0..nlocal {
        if atoms.tag[i] >= 1 && atoms.tag[i] <= n_fixed {
            atoms.force[i] = [0.0; 3];
            dem.torque[i] = [0.0; 3];
        } else {
            atoms.force[i][1] = 0.0;
            dem.torque[i][0] = 0.0;
            dem.torque[i][2] = 0.0;
        }
    }
}

/// Enforce 2D monolayer kinematics and keep fixed floor grains strictly pinned.
fn pin_floor_and_2d_kinematics(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    tracker: Res<SiloTracker>,
    mut floor: ResMut<FloorState>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("pin_floor_and_2d_kinematics");
    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_floor;
    let y_plane = tracker.cfg.y_plane as Real;

    if !floor.initialized {
        floor.pinned = vec![[0.0; 3]; n_fixed as usize];
        for i in 0..nlocal {
            let tag = atoms.tag[i];
            if tag >= 1 && tag <= n_fixed {
                floor.pinned[(tag - 1) as usize] = [
                    atoms.pos[i][0] as f64,
                    atoms.pos[i][1] as f64,
                    atoms.pos[i][2] as f64,
                ];
            }
        }
        floor.initialized = true;
    }

    for i in 0..nlocal {
        let tag = atoms.tag[i];
        if tag >= 1 && tag <= n_fixed {
            let p = floor.pinned[(tag - 1) as usize];
            atoms.pos[i][0] = p[0] as Real;
            atoms.pos[i][1] = p[1] as Real;
            atoms.pos[i][2] = p[2] as Real;
            atoms.vel[i] = [0.0; 3];
            dem.omega[i] = [0.0; 3];
        } else {
            atoms.pos[i][1] = y_plane;
            atoms.vel[i][1] = 0.0;
            dem.omega[i][0] = 0.0;
            dem.omega[i][2] = 0.0;
        }
    }
}

/// On entering the flowing stage: deactivate the blocker wall and initialize recirculation cursor.
fn open_orifice(
    atoms: Res<Atom>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    mut walls: ResMut<Walls>,
    mut tracker: ResMut<SiloTracker>,
) {
    walls.deactivate_by_name("blocker");
    tracker.flow_start_step = run_state.total_cycle;

    let nlocal = atoms.nlocal() as usize;
    let n_fixed = tracker.cfg.n_fixed_floor;
    let mut max_z = tracker.cfg.z_floor + 5.0 * tracker.cfg.dp;
    for i in 0..nlocal {
        if atoms.tag[i] > n_fixed {
            let z = atoms.pos[i][2] as f64;
            if z > max_z {
                max_z = z;
            }
        }
    }
    tracker.z_cursor = max_z + 1.25 * tracker.cfg.dp;
    tracker.x_cursor = 1.5 * tracker.cfg.dp;

    if comm.rank() == 0 {
        println!(
            "Step {}: blocker removed — flat-bottom orifice D0={:.4} m (R={:.2}) open",
            run_state.total_cycle,
            tracker.cfg.orifice_width,
            tracker.cfg.orifice_width / tracker.cfg.dp
        );
    }
}

/// Track cumulative discharge, recirculate exited grains, handle small-R jams, and log CSV.
fn track_discharge_and_recirculate(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut tracker: ResMut<SiloTracker>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("track_discharge_and_recirculate");
    let step = run_state.total_cycle;
    let nlocal = atoms.nlocal() as usize;
    let oz = tracker.cfg.orifice_z;
    let rz = tracker.cfg.recirculate_z;
    let dp = tracker.cfg.dp;
    let silo_w = tracker.cfg.silo_width;
    let recirculate = tracker.cfg.recirculate;

    // 1. Count grains newly crossing downward past orifice_z.
    let mut crossed_this_step = 0usize;
    let mut max_bed_z = tracker.cfg.z_floor + 4.0 * dp;
    let mut to_recirculate: Vec<usize> = Vec::new();

    let n_fixed = tracker.cfg.n_fixed_floor;
    for i in 0..nlocal {
        let tag = atoms.tag[i];
        if tag <= n_fixed {
            continue;
        }
        let z = atoms.pos[i][2] as f64;
        if z > max_bed_z {
            max_bed_z = z;
        }
        if z < oz {
            if tracker.below_orifice.insert(tag) {
                tracker.total_count += 1;
                tracker.total_mass += atoms.mass[i] as f64;
                crossed_this_step += 1;
            }
            if recirculate && z < rz {
                to_recirculate.push(i);
            }
        }
    }

    // 2. Recirculate grains that fell below recirculate_z cleanly to the top free surface.
    if recirculate && !to_recirculate.is_empty() {
        let x_min = 1.5 * dp;
        let x_max = silo_w - 1.5 * dp;
        let x_step = 1.18 * dp;
        if tracker.z_cursor < max_bed_z + 1.2 * dp {
            tracker.z_cursor = max_bed_z + 1.2 * dp;
        }
        for idx in to_recirculate {
            let tag = atoms.tag[idx];
            tracker.below_orifice.remove(&tag);

            atoms.pos[idx][0] = tracker.x_cursor as Real;
            atoms.pos[idx][1] = tracker.cfg.y_plane as Real;
            atoms.pos[idx][2] = tracker.z_cursor as Real;
            atoms.vel[idx] = [0.0, 0.0, -0.05 as Real];
            dem.omega[idx] = [0.0; 3];

            tracker.x_cursor += x_step;
            if tracker.x_cursor > x_max {
                tracker.x_cursor = x_min;
                tracker.z_cursor = (tracker.z_cursor + 1.15 * dp).max(max_bed_z + 1.25 * dp);
            }
        }
    }

    // 3. Avalanche / jam detection for small orifices (R < Rc).
    let stall_limit = tracker.cfg.unjam_stall_steps;
    if crossed_this_step > 0 {
        tracker.steps_since_crossing = 0;
        tracker.active_steps += 1;
    } else {
        tracker.steps_since_crossing += 1;
        // Count as active flow unless we are stalled in a jam.
        if stall_limit == 0 || tracker.steps_since_crossing < stall_limit {
            tracker.active_steps += 1;
        }
    }

    if stall_limit > 0 && tracker.steps_since_crossing >= stall_limit {
        tracker.jam_count += 1;
        tracker.steps_since_crossing = 0;
        // Subtract the stalled window from active_steps (it was jammed, not flowing).
        tracker.active_steps = tracker.active_steps.saturating_sub(stall_limit);

        let xc = 0.5 * silo_w;
        let half_zone = 0.5 * tracker.cfg.orifice_width + 2.5 * dp;
        let z_lo = tracker.cfg.z_floor - 0.5 * dp;
        let z_hi = tracker.cfg.z_floor + 4.5 * dp;
        let vz_pulse = tracker.cfg.unjam_vz;
        for i in 0..nlocal {
            if atoms.tag[i] <= n_fixed {
                continue;
            }
            let x = atoms.pos[i][0] as f64;
            let z = atoms.pos[i][2] as f64;
            if (x - xc).abs() <= half_zone && z >= z_lo && z <= z_hi {
                atoms.vel[i][2] += vz_pulse as Real;
                // Tiny deterministic lateral asymmetry breaks symmetric arches.
                let kick_x = if (atoms.tag[i] % 2) == 0 { 0.08 } else { -0.08 };
                atoms.vel[i][0] += kick_x as Real;
            }
        }
    }

    if step % tracker.cfg.sample_interval != 0 {
        return;
    }

    let t = (step - tracker.flow_start_step) as f64 * atoms.dt;
    let t_active = tracker.active_steps as f64 * atoms.dt;
    let count = tracker.total_count;
    let mass = tracker.total_mass;
    let jams = tracker.jam_count;
    tracker.rows.push((t, t_active, count, mass, jams));

    if comm.rank() == 0 {
        println!(
            "  [mankoc] t={:.4e}s  t_act={:.4e}s  count={}  jams={}",
            t, t_active, count, jams
        );
    }

    write_csv(&tracker, &input, comm.rank());
}

fn write_csv(tracker: &SiloTracker, input: &Input, rank: i32) {
    if rank != 0 {
        return;
    }
    let out_dir = input
        .output_dir
        .clone()
        .unwrap_or_else(|| "examples/bench_mankoc_silo".to_string());
    let data_dir = format!("{}/data", out_dir);
    fs::create_dir_all(&data_dir).ok();
    let path = format!("{}/mankoc_silo_results.csv", data_dir);
    let mut f =
        fs::File::create(&path).unwrap_or_else(|e| panic!("Cannot create {}: {}", path, e));
    writeln!(f, "time,active_time,count,mass,jams").unwrap();
    for (t, ta, c, m, j) in &tracker.rows {
        writeln!(f, "{:.10e},{:.10e},{},{:.10e},{}", t, ta, c, m, j).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn referenced_stage_exists_in_default_config() {
        let config = Config::from_str(include_str!("config.toml"));
        let stages = RunConfig::from_config(&config);
        assert!(stages
            .stages
            .iter()
            .any(|stage| stage.name.as_deref() == Some(FLOWING_STAGE)));
    }
}
