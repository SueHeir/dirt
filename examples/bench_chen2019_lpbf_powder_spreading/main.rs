//! bench_chen2019_lpbf_powder_spreading — 1:1 replication of Chen et al. (2019)
//! LPBF powder-bed spreading DEM benchmark.
//!
//! Reference: H. Chen, Q. Wei, Y. Zhang, F. Chen, Y. Shi, W. Yan,
//! "Powder-spreading mechanisms in powder-bed-based additive manufacturing:
//! experiments and computational modeling", Acta Materialia 179 (2019) 158-171,
//! doi:10.1016/j.actamat.2019.08.030.
//!
//! Physics (Chen et al. 2019 Section 3 & Table 1):
//! - AISI 316L stainless steel spherical powder:
//!   rho = 7800 kg/m^3, E = 2.2e9 Pa (100x softened for Rayleigh dt),
//!   nu = 0.3, e = 0.9, mu_s = 0.62, mu_r = 0.0 (shape irregularity lumped
//!   into mu_s per Sec. 3), JKR cohesion gamma = 0.097 mJ/m^2 (`jkr_full`),
//!   g = 9.8 m/s^2.
//! - Periodic Y boundaries, flat 316L baseplate at z = 0, rectangular scraping
//!   rake (blade) with clearance H translating at speed V along +X.
//! - Outputs:
//!   - `summary.json`: relative packing density rho_w (Eq. 1), clipped volume
//!     fraction, axial enclosure statistics (mean/std/CV/min/max), surface
//!     height mean / RMS roughness Rq / void area fraction, NMFR Q_bar, and
//!     excess-pile audit count.
//!   - `enclosures.csv`: axial sub-enclosure packing density rho_e(x) along X.
//!   - `height_profile.csv`: axial surface height profile z_surf(x).
//!   - `flow_trace.csv`: spreading-stage blade position, deposited mass, and
//!     normalized mass flow rate Q(t), plus diagnostics: atom count, furthest
//!     particle x, and the number of particles already in the ROI ahead of the
//!     blade (pile runout).

use dirt_core::dirt_atom::{DemAtom, MaterialTable, SQRT_5_6};
use dirt_core::dirt_wall::{WallMotion, Walls};
use dirt_core::prelude::*;
use serde::Deserialize;
use std::fs;
use std::io::Write as IoWrite;

const SETTLING_STAGE: &str = "settling";
const SPREADING_STAGE: &str = "spreading";
const RELAXING_STAGE: &str = "relaxing";

const BLADE_FRONT: &str = "blade_front";
const BLADE_BOTTOM: &str = "blade_bottom";
const BLADE_BACK: &str = "blade_back";
const PILE_FRONT: &str = "pile_front";
const PILE_BACK: &str = "pile_back";

/// `[chen2019_spreading]` configuration parameters.
#[derive(Deserialize, Clone)]
#[serde(default)]
struct SpreadingConfig {
    /// Nominal powder layer thickness / blade-baseplate gap H (m).
    layer_gap: f64,
    /// Recoater blade translation speed V along +X (m/s).
    blade_speed: f64,
    /// Rectangular recoater blade thickness along X (m).
    blade_thickness: f64,
    /// Initial X coordinate of the blade front face at start of spreading (m).
    blade_start_x: f64,
    /// Final X coordinate of the blade front face where spreading stops (m).
    blade_end_x: f64,
    /// Domain height z_high for blade front/back upper bound (m).
    blade_top_z: f64,
    /// Periodic domain width W along Y (m).
    domain_width: f64,
    /// Lower X bound of the steady-state measurement ROI (m).
    meas_x_low: f64,
    /// Upper X bound of the steady-state measurement ROI (m).
    meas_x_high: f64,
    /// Number of axial sub-enclosures in [meas_x_low, meas_x_high] (Fig. 5b).
    n_enclosures: usize,
    /// Bulk solid density rho_0 of the alloy (kg/m^3; 7800.0 for 316L).
    bulk_density: f64,
    /// Surface height grid cell size dx = dy (m) for roughness Rq and void area.
    surface_grid_dx: f64,
    /// Sampling interval (timesteps) during spreading.
    sample_interval: usize,
    /// Sampling/write interval (timesteps) during relaxing (typically = relax steps).
    relax_write_interval: usize,
    /// Maximum particle radius (m) for blade bound padding.
    max_radius: f64,
    /// v2 setup: place the ROI after the toe of the slumped pile, measured when
    /// the blade starts. `meas_x_low/high` and `blade_end_x` from the config are
    /// then a lower bound and are shifted downstream as a block.
    roi_after_toe: bool,
    /// Particle-x quantile taken as the toe of the slumped pile (e.g. 0.99), so a
    /// few free-rolling escapees do not define it.
    toe_quantile: f64,
    /// Gap between the toe and the ROI start (m).
    toe_margin: f64,
    /// Largest permitted blade end x (m); the shifted ROI is clamped to fit.
    x_limit: f64,
}

impl Default for SpreadingConfig {
    fn default() -> Self {
        Self {
            layer_gap: 140.0e-6,
            blade_speed: 0.1,
            blade_thickness: 400.0e-6,
            blade_start_x: 0.35e-3,
            blade_end_x: 4.50e-3,
            blade_top_z: 3.0e-3,
            domain_width: 0.8e-3,
            meas_x_low: 1.50e-3,
            meas_x_high: 3.90e-3,
            n_enclosures: 10,
            bulk_density: 7800.0,
            surface_grid_dx: 70.0e-6,
            sample_interval: 2000,
            relax_write_interval: 10000,
            max_radius: 50.0e-6,
            roi_after_toe: false,
            toe_quantile: 0.99,
            toe_margin: 200.0e-6,
            x_limit: f64::INFINITY,
        }
    }
}

/// Runtime tracker for blade position, spreading flow rate, and final bed diagnostics.
struct SpreadingTracker {
    cfg: SpreadingConfig,
    blade_front_x: f64,
    blade_stopped: bool,
    spread_step: usize,
    relax_step: usize,
    prev_bed_mass: f64,
    prev_sample_time: f64,
    /// (time_s, blade_front_x_m, deposited_mass_kg, nmfr_q, n_roi_particles)
    flow_rows: Vec<(f64, f64, f64, f64, usize)>,
    /// Diagnostics per flow sample, parallel to `flow_rows`:
    /// (n_atoms_local, x_max_m, n_runout_in_roi). `n_runout_in_roi` counts
    /// particles inside the ROI x-range that are already *ahead* of the blade
    /// front (pile runout reaching the ROI before the rake does). Outputs only;
    /// no effect on the dynamics.
    flow_diag: Vec<(usize, f64, usize)>,
    /// Maximum dimensionless overlap delta / R_min observed during spreading.
    max_overlap_ratio: f64,
    /// Toe x of the slumped pile at blade start (m); NaN when not measured.
    toe_x: f64,
    /// Particles already inside the (final) ROI x-range at blade start.
    n_in_roi_at_start: usize,
    /// True if the ROI could not be placed after the toe within `x_limit`.
    roi_clamped: bool,
}

impl SpreadingTracker {
    fn new(cfg: SpreadingConfig) -> Self {
        let blade_front_x = cfg.blade_start_x;
        Self {
            cfg,
            blade_front_x,
            blade_stopped: false,
            spread_step: 0,
            relax_step: 0,
            prev_bed_mass: 0.0,
            prev_sample_time: 0.0,
            flow_rows: Vec::new(),
            flow_diag: Vec::new(),
            max_overlap_ratio: 0.0,
            toe_x: f64::NAN,
            n_in_roi_at_start: 0,
            roi_clamped: false,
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
        config.section::<SpreadingConfig>("chen2019_spreading")
    };

    app.add_resource(SpreadingTracker::new(cfg));

    // Deactivate blade walls on entering settling stage so powder settles cleanly.
    app.add_update_system(
        init_settling.run_if(on_enter_stage(SETTLING_STAGE)),
        ParticleSimScheduleSet::PreInitialIntegration,
    );

    // On entering spreading stage: remove temporary pile gates and activate moving blade.
    app.add_update_system(
        start_spreading.run_if(on_enter_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PreInitialIntegration,
    );

    // During spreading: keep blade plane bounds synchronized with blade translation.
    app.add_update_system(
        sync_blade_bounds.run_if(in_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PreForce,
    );

    // During spreading: exact C1-continuous contact for the two bottom edges of the rectangular blade.
    app.add_update_system(
        blade_corner_contact.run_if(in_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PostForce,
    );

    // During spreading: sample flow rate Q(t) and blade progress.
    app.add_update_system(
        sample_spreading_flow.run_if(in_stage(SPREADING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    // On entering relaxing stage: deactivate blade so bed settles freely.
    app.add_update_system(
        start_relaxing.run_if(on_enter_stage(RELAXING_STAGE)),
        ParticleSimScheduleSet::PreInitialIntegration,
    );

    // During relaxing: compute and write final bed metrics.
    app.add_update_system(
        finalize_relaxing.run_if(in_stage(RELAXING_STAGE)),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.start();
}

fn set_blade_plane_bounds(walls: &mut Walls, cfg: &SpreadingConfig, x_front: f64, speed: f64) {
    let x_back = x_front - cfg.blade_thickness;
    let pad = 2.0 * cfg.max_radius;
    let half_t = 0.5 * cfg.blade_thickness;

    for wall in &mut walls.planes {
        match wall.name.as_deref() {
            Some(BLADE_FRONT) => {
                wall.point_x = x_front;
                wall.velocity = [speed, 0.0, 0.0];
                wall.bound_x_low = x_front - half_t;
                wall.bound_x_high = x_front + pad;
                wall.bound_z_low = cfg.layer_gap;
                wall.bound_z_high = cfg.blade_top_z;
            }
            Some(BLADE_BOTTOM) => {
                wall.point_z = cfg.layer_gap;
                wall.velocity = [speed, 0.0, 0.0];
                wall.bound_x_low = x_back;
                wall.bound_x_high = x_front;
                wall.bound_z_low = 0.0;
                wall.bound_z_high = cfg.layer_gap + half_t;
            }
            Some(BLADE_BACK) => {
                wall.point_x = x_back;
                wall.velocity = [speed, 0.0, 0.0];
                wall.bound_x_low = x_back - pad;
                wall.bound_x_high = x_back + half_t;
                wall.bound_z_low = cfg.layer_gap;
                wall.bound_z_high = cfg.blade_top_z;
            }
            _ => {}
        }
    }
}

fn init_settling(mut walls: ResMut<Walls>, comm: Res<CommResource>) {
    walls.deactivate_by_name(BLADE_FRONT);
    walls.deactivate_by_name(BLADE_BOTTOM);
    walls.deactivate_by_name(BLADE_BACK);
    if comm.rank() == 0 {
        println!("[chen2019] Stage 1: settling delivery pile (blade deactivated)");
    }
}

fn start_spreading(
    atoms: Res<Atom>,
    mut walls: ResMut<Walls>,
    mut tracker: ResMut<SpreadingTracker>,
    comm: Res<CommResource>,
) {
    // Serial only (the bench runs on one rank): positions of all particles.
    let nlocal = atoms.nlocal() as usize;
    let mut xs: Vec<f64> = (0..nlocal).map(|i| atoms.pos[i][0] as f64).collect();
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if !xs.is_empty() {
        let q = tracker.cfg.toe_quantile.clamp(0.0, 1.0);
        let k = ((q * (xs.len() - 1) as f64).round() as usize).min(xs.len() - 1);
        tracker.toe_x = xs[k];
    }
    if tracker.cfg.roi_after_toe && tracker.toe_x.is_finite() {
        let toe_x = tracker.toe_x;
        let cfg = &mut tracker.cfg;
        let l_meas = cfg.meas_x_high - cfg.meas_x_low;
        let post = cfg.blade_end_x - cfg.meas_x_high;
        let mut lo = cfg.meas_x_low.max(toe_x + cfg.toe_margin);
        let mut clamped = false;
        if lo + l_meas + post > cfg.x_limit {
            lo = cfg.x_limit - post - l_meas;
            clamped = true;
        }
        cfg.meas_x_low = lo;
        cfg.meas_x_high = lo + l_meas;
        cfg.blade_end_x = lo + l_meas + post;
        tracker.roi_clamped = clamped;
    }
    let (lo, hi) = (tracker.cfg.meas_x_low, tracker.cfg.meas_x_high);
    tracker.n_in_roi_at_start = xs.iter().filter(|&&x| x >= lo && x < hi).count();
    if comm.rank() == 0 {
        println!(
            "[chen2019] blade start: toe(q={:.2})={:.3} mm, ROI=[{:.3},{:.3}] mm, blade_end={:.3} mm, n_in_roi={}, clamped={}",
            tracker.cfg.toe_quantile,
            tracker.toe_x * 1e3,
            lo * 1e3,
            hi * 1e3,
            tracker.cfg.blade_end_x * 1e3,
            tracker.n_in_roi_at_start,
            tracker.roi_clamped,
        );
    }

    walls.deactivate_by_name(PILE_FRONT);
    walls.deactivate_by_name(PILE_BACK);

    walls.activate_by_name(BLADE_FRONT);
    walls.activate_by_name(BLADE_BOTTOM);
    walls.activate_by_name(BLADE_BACK);

    let x_front = tracker.cfg.blade_start_x;
    let speed = tracker.cfg.blade_speed;
    for wall in &mut walls.planes {
        if matches!(
            wall.name.as_deref(),
            Some(BLADE_FRONT) | Some(BLADE_BOTTOM) | Some(BLADE_BACK)
        ) {
            wall.motion = WallMotion::ConstantVelocity;
        }
    }
    set_blade_plane_bounds(&mut walls, &tracker.cfg, x_front, speed);
    tracker.blade_front_x = x_front;
    tracker.blade_stopped = false;
    tracker.spread_step = 0;

    if comm.rank() == 0 {
        println!(
            "[chen2019] Stage 2: spreading H={:.1} um, V={:.1} mm/s, x_blade={:.2}->{:.2} mm",
            tracker.cfg.layer_gap * 1e6,
            speed * 1e3,
            x_front * 1e3,
            tracker.cfg.blade_end_x * 1e3,
        );
    }
}

fn sync_blade_bounds(mut walls: ResMut<Walls>, mut tracker: ResMut<SpreadingTracker>) {
    // Read current front X advanced by `wall_move` in PreInitialIntegration.
    let mut x_front = tracker.blade_front_x;
    for wall in &walls.planes {
        if wall.name.as_deref() == Some(BLADE_FRONT) {
            x_front = wall.point_x;
            break;
        }
    }

    if x_front >= tracker.cfg.blade_end_x {
        x_front = tracker.cfg.blade_end_x;
        tracker.blade_stopped = true;
        for wall in &mut walls.planes {
            if matches!(
                wall.name.as_deref(),
                Some(BLADE_FRONT) | Some(BLADE_BOTTOM) | Some(BLADE_BACK)
            ) {
                wall.motion = WallMotion::Static;
                wall.velocity = [0.0, 0.0, 0.0];
            }
        }
        set_blade_plane_bounds(&mut walls, &tracker.cfg, x_front, 0.0);
    } else {
        set_blade_plane_bounds(&mut walls, &tracker.cfg, x_front, tracker.cfg.blade_speed);
    }
    tracker.blade_front_x = x_front;
}

/// Exact Hertz-Tsuji normal + Coulomb sliding tangential contact for the two
/// bottom edges `(x_front, H)` and `(x_back, H)` of the rectangular blade.
/// Only acts on particles whose centers lie strictly in the exterior corner
/// quadrants (`x > x_front && z < H` or `x < x_back && z < H`), so there is
/// zero overlap with the flat `blade_front`, `blade_bottom`, and `blade_back`
/// plane walls.
fn blade_corner_contact(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    material_table: Res<MaterialTable>,
    mut tracker: ResMut<SpreadingTracker>,
) {
    let mut dem = registry.expect_mut::<DemAtom>("blade_corner_contact");
    let nlocal = atoms.nlocal() as usize;
    let x_front = tracker.blade_front_x;
    let x_back = x_front - tracker.cfg.blade_thickness;
    let h = tracker.cfg.layer_gap;
    let vx_blade = if tracker.blade_stopped {
        0.0
    } else {
        tracker.cfg.blade_speed
    };

    for i in 0..nlocal {
        let px = atoms.pos[i][0] as f64;
        let pz = atoms.pos[i][2] as f64;
        if pz >= h {
            continue;
        }
        let r = dem.radius[i] as f64;
        if h - pz >= r {
            continue;
        }

        let corner_x = if px > x_front && px - x_front < r {
            x_front
        } else if px < x_back && x_back - px < r {
            x_back
        } else {
            continue;
        };

        let dx = px - corner_x;
        let dz = pz - h;
        let dist = (dx * dx + dz * dz).sqrt();
        if dist >= r || dist < 1e-15 {
            continue;
        }

        let delta = r - dist;
        let ratio = delta / r;
        if ratio > tracker.max_overlap_ratio {
            tracker.max_overlap_ratio = ratio;
        }

        let nx = dx / dist;
        let nz = dz / dist;

        let mat_i = atoms.atom_type[i] as usize;
        let e_eff = material_table.e_eff_ij[mat_i][mat_i];
        let beta = material_table.beta_ij[mat_i][mat_i];
        let mu = material_table.friction_ij[mat_i][mat_i];
        let mass = atoms.mass[i] as f64;

        let vx_rel = atoms.vel[i][0] as f64 - vx_blade;
        let vy_rel = atoms.vel[i][1] as f64;
        let vz_rel = atoms.vel[i][2] as f64;

        let vn = vx_rel * nx + vz_rel * nz;
        // Normal Hertz elastic + Tsuji damping (R* = r for particle-wall edge).
        let k_n = (4.0 / 3.0) * e_eff * (r * delta).sqrt();
        let s_n = 2.0 * e_eff * (r * delta).sqrt();
        let gamma_n = -2.0 * SQRT_5_6 * beta * (s_n * mass).sqrt();
        let f_n = (k_n * delta - gamma_n * vn).max(0.0);

        let mut fx = f_n * nx;
        let mut fy = 0.0;
        let mut fz = f_n * nz;

        // Instantaneous Coulomb sliding friction opposing relative surface velocity.
        if mu > 0.0 && f_n > 0.0 {
            let ox = dem.omega[i][0] as f64;
            let oy = dem.omega[i][1] as f64;
            let oz = dem.omega[i][2] as f64;
            // v_surf = v_rel - r * (omega x n) with n = (nx, 0, nz)
            let vs_x = vx_rel - r * (oy * nz);
            let vs_y = vy_rel - r * (oz * nx - ox * nz);
            let vs_z = vz_rel - r * (-oy * nx);
            let vs_n = vs_x * nx + vs_z * nz;
            let vt_x = vs_x - vs_n * nx;
            let vt_y = vs_y;
            let vt_z = vs_z - vs_n * nz;
            let vt_mag = (vt_x * vt_x + vt_y * vt_y + vt_z * vt_z).sqrt();
            if vt_mag > 1e-12 {
                let ft_mag = mu * f_n;
                let ftx = -ft_mag * vt_x / vt_mag;
                let fty = -ft_mag * vt_y / vt_mag;
                let ftz = -ft_mag * vt_z / vt_mag;
                fx += ftx;
                fy += fty;
                fz += ftz;
                // Torque = (-r * n) x ft
                let tx = -r * (-nz * fty);
                let ty = -r * (nz * ftx - nx * ftz);
                let tz = -r * (nx * fty);
                dem.torque[i][0] += tx as Real;
                dem.torque[i][1] += ty as Real;
                dem.torque[i][2] += tz as Real;
            }
        }

        atoms.force[i][0] += fx as Real;
        atoms.force[i][1] += fy as Real;
        atoms.force[i][2] += fz as Real;
    }
}

fn sample_spreading_flow(
    atoms: Res<Atom>,
    mut tracker: ResMut<SpreadingTracker>,
    comm: Res<CommResource>,
) {
    tracker.spread_step += 1;
    if tracker.spread_step % tracker.cfg.sample_interval != 0 {
        return;
    }

    let nlocal = atoms.nlocal() as usize;
    let x_back = tracker.blade_front_x - tracker.cfg.blade_thickness;
    let mut local_bed_mass = 0.0_f64;
    let mut local_roi_count = 0_usize;
    let mut x_max = f64::NEG_INFINITY;
    let mut n_runout_in_roi = 0_usize;

    for i in 0..nlocal {
        let px = atoms.pos[i][0] as f64;
        x_max = x_max.max(px);
        if px > tracker.blade_front_x
            && px >= tracker.cfg.meas_x_low
            && px <= tracker.cfg.meas_x_high
        {
            n_runout_in_roi += 1;
        }
        if px < x_back && px >= tracker.cfg.meas_x_low {
            local_bed_mass += atoms.mass[i] as f64;
            if px <= tracker.cfg.meas_x_high {
                local_roi_count += 1;
            }
        }
    }

    let t = tracker.spread_step as f64 * atoms.dt;
    let dt_sample = t - tracker.prev_sample_time;
    let dm = (local_bed_mass - tracker.prev_bed_mass).max(0.0);
    let q_ideal = tracker.cfg.bulk_density
        * tracker.cfg.blade_speed
        * tracker.cfg.layer_gap
        * tracker.cfg.domain_width;
    let nmfr = if dt_sample > 0.0 && q_ideal > 0.0 && !tracker.blade_stopped {
        (dm / dt_sample) / q_ideal
    } else {
        0.0
    };

    tracker.prev_bed_mass = local_bed_mass;
    tracker.prev_sample_time = t;
    let xb = tracker.blade_front_x;
    tracker
        .flow_rows
        .push((t, xb, local_bed_mass, nmfr, local_roi_count));
    tracker.flow_diag.push((nlocal, x_max, n_runout_in_roi));

    if comm.rank() == 0 && tracker.spread_step % (tracker.cfg.sample_interval * 10) == 0 {
        println!(
            "  [spread] t={:.3} ms  x_blade={:.3} mm  roi_n={}  Q={:.3}",
            t * 1e3,
            tracker.blade_front_x * 1e3,
            local_roi_count,
            nmfr
        );
    }
}

fn start_relaxing(
    mut walls: ResMut<Walls>,
    mut tracker: ResMut<SpreadingTracker>,
    comm: Res<CommResource>,
) {
    walls.deactivate_by_name(BLADE_FRONT);
    walls.deactivate_by_name(BLADE_BOTTOM);
    walls.deactivate_by_name(BLADE_BACK);
    tracker.relax_step = 0;
    if comm.rank() == 0 {
        println!("[chen2019] Stage 3: relaxing spread powder bed");
    }
}

/// Exact volume of a sphere of radius `r` centered at `zc` that lies inside
/// the horizontal slab `[z_lo, z_hi]`.
fn sphere_slab_volume(zc: f64, r: f64, z_lo: f64, z_hi: f64) -> f64 {
    let a = (z_lo - zc).clamp(-r, r);
    let b = (z_hi - zc).clamp(-r, r);
    if b <= a {
        return 0.0;
    }
    // Integral of pi * (r^2 - u^2) du from a to b
    std::f64::consts::PI * (r * r * (b - a) - (b * b * b - a * a * a) / 3.0)
}

fn finalize_relaxing(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    mut tracker: ResMut<SpreadingTracker>,
    input: Res<Input>,
    comm: Res<CommResource>,
) {
    tracker.relax_step += 1;
    if tracker.relax_step % tracker.cfg.relax_write_interval != 0 {
        return;
    }
    if comm.rank() != 0 {
        return;
    }

    let dem = registry.expect::<DemAtom>("finalize_relaxing");
    let cfg = &tracker.cfg;
    let nlocal = atoms.nlocal() as usize;

    let l_meas = cfg.meas_x_high - cfg.meas_x_low;
    let w = cfg.domain_width;
    let h = cfg.layer_gap;
    let vol_roi = l_meas * w * h;

    let n_enc = cfg.n_enclosures.max(1);
    let dx_enc = l_meas / n_enc as f64;
    let mut enc_mass = vec![0.0_f64; n_enc];
    let mut enc_vol_clipped = vec![0.0_f64; n_enc];

    // Fine 2D surface height grid over ROI [meas_x_low, meas_x_high] x [0, W]
    let nx_grid = ((l_meas / cfg.surface_grid_dx).round() as usize).max(10);
    let ny_grid = ((w / cfg.surface_grid_dx).round() as usize).max(4);
    let gx = l_meas / nx_grid as f64;
    let gy = w / ny_grid as f64;
    let mut z_grid = vec![0.0_f64; nx_grid * ny_grid];

    let mut total_roi_mass = 0.0_f64;
    let mut total_roi_vol_clipped = 0.0_f64;
    let mut n_roi = 0_usize;
    let mut n_pile_remaining = 0_usize;
    let mut ke_roi = 0.0_f64;

    for i in 0..nlocal {
        let px = atoms.pos[i][0] as f64;
        let py = atoms.pos[i][1] as f64;
        let pz = atoms.pos[i][2] as f64;
        let r = dem.radius[i] as f64;
        let m = atoms.mass[i] as f64;

        if px > cfg.blade_end_x {
            n_pile_remaining += 1;
        }

        if px >= cfg.meas_x_low && px < cfg.meas_x_high && pz <= h + 2.0 * cfg.max_radius {
            n_roi += 1;
            total_roi_mass += m;
            let v_clip = sphere_slab_volume(pz, r, 0.0, h);
            total_roi_vol_clipped += v_clip;

            let vx = atoms.vel[i][0] as f64;
            let vy = atoms.vel[i][1] as f64;
            let vz = atoms.vel[i][2] as f64;
            ke_roi += 0.5 * m * (vx * vx + vy * vy + vz * vz);

            let e_idx = (((px - cfg.meas_x_low) / dx_enc).floor() as usize).min(n_enc - 1);
            enc_mass[e_idx] += m;
            enc_vol_clipped[e_idx] += v_clip;

            // Project particle spherical cap onto surface height grid.
            let ix_lo = (((px - r - cfg.meas_x_low) / gx).floor() as isize).max(0) as usize;
            let ix_hi =
                (((px + r - cfg.meas_x_low) / gx).floor() as isize).min(nx_grid as isize - 1);
            let iy_lo = (((py - r) / gy).floor() as isize).max(0) as usize;
            let iy_hi = (((py + r) / gy).floor() as isize).min(ny_grid as isize - 1);
            if ix_hi >= ix_lo as isize && iy_hi >= iy_lo as isize {
                for ix in ix_lo..=(ix_hi as usize) {
                    let cx = cfg.meas_x_low + (ix as f64 + 0.5) * gx;
                    let dx = cx - px;
                    for iy in iy_lo..=(iy_hi as usize) {
                        let cy = (iy as f64 + 0.5) * gy;
                        let dy = cy - py;
                        let r2_rem = r * r - dx * dx - dy * dy;
                        if r2_rem > 0.0 {
                            let z_top = pz + r2_rem.sqrt();
                            let cell = ix * ny_grid + iy;
                            if z_top > z_grid[cell] {
                                z_grid[cell] = z_top;
                            }
                        }
                    }
                }
            }
        }
    }

    // Packing density (Chen et al. 2019 Eq. 1)
    let rho_w = total_roi_mass / (cfg.bulk_density * vol_roi);
    let rho_w_clipped = total_roi_vol_clipped / vol_roi;

    // Enclosure statistics
    let vol_enc = dx_enc * w * h;
    let enc_rhos: Vec<f64> = enc_mass
        .iter()
        .map(|&m| m / (cfg.bulk_density * vol_enc))
        .collect();
    let enc_mean = enc_rhos.iter().sum::<f64>() / n_enc as f64;
    let enc_var = enc_rhos
        .iter()
        .map(|&r| (r - enc_mean) * (r - enc_mean))
        .sum::<f64>()
        / n_enc as f64;
    let enc_std = enc_var.sqrt();
    let enc_cv = if enc_mean > 0.0 {
        enc_std / enc_mean
    } else {
        0.0
    };
    let enc_min = enc_rhos.iter().copied().fold(f64::INFINITY, f64::min);
    let enc_max = enc_rhos.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    // Surface uniformity metrics
    let n_cells = z_grid.len() as f64;
    let void_cells = z_grid.iter().filter(|&&z| z <= 1e-12).count();
    let void_area_fraction = void_cells as f64 / n_cells;
    let z_mean = z_grid.iter().sum::<f64>() / n_cells;
    let z_var = z_grid
        .iter()
        .map(|&z| (z - z_mean) * (z - z_mean))
        .sum::<f64>()
        / n_cells;
    let surface_rq = z_var.sqrt();

    // Steady-state NMFR Q_bar while blade was inside ROI
    let steady_qs: Vec<f64> = tracker
        .flow_rows
        .iter()
        .filter(|&&(_, xb, _, q, _)| {
            xb >= cfg.meas_x_low + cfg.blade_thickness
                && xb <= cfg.meas_x_high + cfg.blade_thickness
                && q > 0.0
        })
        .map(|&(_, _, _, q, _)| q)
        .collect();
    let nmfr_mean = if !steady_qs.is_empty() {
        steady_qs.iter().sum::<f64>() / steady_qs.len() as f64
    } else {
        rho_w
    };
    let nmfr_std = if steady_qs.len() > 1 {
        let v = steady_qs
            .iter()
            .map(|&q| (q - nmfr_mean) * (q - nmfr_mean))
            .sum::<f64>()
            / steady_qs.len() as f64;
        v.sqrt()
    } else {
        0.0
    };
    let nmfr_cv = if nmfr_mean > 0.0 {
        nmfr_std / nmfr_mean
    } else {
        0.0
    };

    let out_dir = input
        .output_dir
        .clone()
        .unwrap_or_else(|| "examples/bench_chen2019_lpbf_powder_spreading/out".to_string());
    fs::create_dir_all(&out_dir).ok();

    // Write summary.json
    let summary_path = format!("{}/summary.json", out_dir);
    let mut f = fs::File::create(&summary_path)
        .unwrap_or_else(|e| panic!("Cannot create {}: {}", summary_path, e));
    writeln!(
        f,
        "{{\n  \"layer_gap_um\": {:.3},\n  \"blade_speed_mm_s\": {:.3},\n  \"packing_density_pct\": {:.4},\n  \"packing_density_clipped_pct\": {:.4},\n  \"enclosure_mean_pct\": {:.4},\n  \"enclosure_std_pct\": {:.4},\n  \"enclosure_cv\": {:.6},\n  \"enclosure_min_pct\": {:.4},\n  \"enclosure_max_pct\": {:.4},\n  \"surface_z_mean_um\": {:.4},\n  \"surface_rq_um\": {:.4},\n  \"void_area_fraction\": {:.6},\n  \"nmfr_mean\": {:.6},\n  \"nmfr_cv\": {:.6},\n  \"n_particles_total\": {},\n  \"n_particles_roi\": {},\n  \"n_pile_remaining\": {},\n  \"ke_roi_j\": {:.6e},\n  \"max_overlap_ratio\": {:.6},\n  \"toe_x_mm\": {:.6},\n  \"roi_x_low_mm\": {:.6},\n  \"roi_x_high_mm\": {:.6},\n  \"n_in_roi_at_blade_start\": {},\n  \"roi_clamped\": {}\n}}",
        h * 1e6,
        cfg.blade_speed * 1e3,
        rho_w * 100.0,
        rho_w_clipped * 100.0,
        enc_mean * 100.0,
        enc_std * 100.0,
        enc_cv,
        enc_min * 100.0,
        enc_max * 100.0,
        z_mean * 1e6,
        surface_rq * 1e6,
        void_area_fraction,
        nmfr_mean,
        nmfr_cv,
        nlocal,
        n_roi,
        n_pile_remaining,
        ke_roi,
        tracker.max_overlap_ratio,
        if tracker.toe_x.is_finite() { tracker.toe_x * 1e3 } else { -1.0 },
        cfg.meas_x_low * 1e3,
        cfg.meas_x_high * 1e3,
        tracker.n_in_roi_at_start,
        tracker.roi_clamped,
    )
    .unwrap();

    // Write enclosures.csv
    let enc_path = format!("{}/enclosures.csv", out_dir);
    let mut fe = fs::File::create(&enc_path)
        .unwrap_or_else(|e| panic!("Cannot create {}: {}", enc_path, e));
    writeln!(fe, "enclosure_idx,x_center_mm,rho_e_pct,rho_e_clipped_pct").unwrap();
    for (idx, (&re, &vc)) in enc_rhos.iter().zip(enc_vol_clipped.iter()).enumerate() {
        let xc = cfg.meas_x_low + (idx as f64 + 0.5) * dx_enc;
        writeln!(
            fe,
            "{},{:.6},{:.4},{:.4}",
            idx,
            xc * 1e3,
            re * 100.0,
            (vc / vol_enc) * 100.0
        )
        .unwrap();
    }

    // Write height_profile.csv (averaged over Y for each X slice)
    let hp_path = format!("{}/height_profile.csv", out_dir);
    let mut fh = fs::File::create(&hp_path)
        .unwrap_or_else(|e| panic!("Cannot create {}: {}", hp_path, e));
    writeln!(fh, "x_mm,z_mean_um,z_max_um,void_frac").unwrap();
    for ix in 0..nx_grid {
        let cx = cfg.meas_x_low + (ix as f64 + 0.5) * gx;
        let mut s = 0.0_f64;
        let mut mx = 0.0_f64;
        let mut vc = 0_usize;
        for iy in 0..ny_grid {
            let z = z_grid[ix * ny_grid + iy];
            s += z;
            if z > mx {
                mx = z;
            }
            if z <= 1e-12 {
                vc += 1;
            }
        }
        writeln!(
            fh,
            "{:.6},{:.4},{:.4},{:.4}",
            cx * 1e3,
            (s / ny_grid as f64) * 1e6,
            mx * 1e6,
            vc as f64 / ny_grid as f64
        )
        .unwrap();
    }

    // Write flow_trace.csv
    let fl_path = format!("{}/flow_trace.csv", out_dir);
    let mut ff = fs::File::create(&fl_path)
        .unwrap_or_else(|e| panic!("Cannot create {}: {}", fl_path, e));
    writeln!(
        ff,
        "time_s,blade_x_mm,bed_mass_kg,nmfr,n_roi,n_atoms,x_max_mm,n_runout_in_roi"
    )
    .unwrap();
    for (&(t, xb, m, q, nr), &(na, xm, nro)) in tracker.flow_rows.iter().zip(&tracker.flow_diag) {
        writeln!(
            ff,
            "{:.8e},{:.6},{:.8e},{:.6},{},{},{:.6},{}",
            t,
            xb * 1e3,
            m,
            q,
            nr,
            na,
            xm * 1e3,
            nro
        )
        .unwrap();
    }

    println!(
        "[chen2019] DONE: rho_w={:.2}% (clipped={:.2}%), enc_CV={:.3}, z_mean={:.1} um, Rq={:.1} um, void={:.1}%, n_roi={}, pile_rem={}",
        rho_w * 100.0,
        rho_w_clipped * 100.0,
        enc_cv,
        z_mean * 1e6,
        surface_rq * 1e6,
        void_area_fraction * 100.0,
        n_roi,
        n_pile_remaining
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn referenced_stages_exist_in_default_config() {
        let config = Config::from_str(include_str!("config.toml"));
        let stages = RunConfig::from_config(&config);
        for name in [SETTLING_STAGE, SPREADING_STAGE, RELAXING_STAGE] {
            assert!(
                stages
                    .stages
                    .iter()
                    .any(|stage| stage.name.as_deref() == Some(name)),
                "missing stage {name} in default config.toml"
            );
        }
    }

    #[test]
    fn sphere_slab_volume_exact_bounds() {
        let r = 50.0e-6;
        let full = (4.0 / 3.0) * std::f64::consts::PI * r * r * r;
        assert!((sphere_slab_volume(r, r, 0.0, 3.0 * r) - full).abs() < 1e-24);
        assert!((sphere_slab_volume(0.0, r, 0.0, 3.0 * r) - 0.5 * full).abs() < 1e-24);
        assert_eq!(sphere_slab_volume(3.0 * r, r, 0.0, r), 0.0);
    }
}
