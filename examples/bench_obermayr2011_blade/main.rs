//! bench_obermayr2011_blade — 1:1 replication of Obermayr et al. (2011)
//! triaxial-calibrated cohesionless soil bulldozer blade draft-force benchmark.
//!
//! Reference: M. Obermayr, K. Dressler, C. Vrettos, P. Eberhard (2011),
//! "Prediction of draft forces in cohesionless soil with the Discrete Element
//! Method", Journal of Terramechanics 48(5):347-358,
//! doi:10.1016/j.jterra.2011.08.003.
//!
//! Supports three modes via `[obermayr_blade]` in TOML:
//! 1. `mode = "triaxial"` — Cubic frictionless-wall triaxial compression cell
//!    (Section 2.3, Fig. 2) with servo-controlled lateral walls at constant
//!    confining stress `sigma3` and constant-rate top platen compression,
//!    measuring `sigma1/sigma3`, volumetric strain `eps_v`, and peak internal
//!    friction angle `phi = arcsin((sigma1 - sigma3)/(sigma1 + sigma3))`.
//! 2. `mode = "prepare_bed"` — Gravity-settled granular bed in the 300x300 mm
//!    soil box, leveled at `z_surface` and exported to `bed.csv` (`x,y,z,radius`)
//!    so all `(w, z)` blade cuts share the exact same initial packing density
//!    (Section 2.4.2).
//! 3. `mode = "blade"` — Finite-width, finite-depth rigid bulldozer blade
//!    (oriented bounding box of width `w`, cutting depth `z_cut`, thickness
//!    `blade_thickness`, rake angle `rake_angle_deg`) translating at constant
//!    velocity `v_blade` in `+x`, recording total 3D reaction force `(Fx, Fy, Fz)`
//!    versus cutting distance `x_disp` to `blade_force.csv`.
//!
//! Supports `lock_rotation = true` (exact Obermayr et al. 2011 non-rotational
//! spherical particles, Section 2.2.3) as well as free rotation with DIRT's
//! native `rolling_model` (`type_c`, `sds`, `constant`) for rolling-resistance
//! comparison.

use dirt_core::dirt_atom::{DemAtom, MaterialTable, SQRT_5_6};
use dirt_core::prelude::*;
use serde::Deserialize;
use std::collections::HashMap;
use std::f64::consts::PI;
use std::fs;
use std::io::Write as IoWrite;

/// `[obermayr_blade]` TOML configuration.
#[derive(Deserialize, Clone)]
#[serde(default)]
struct ObermayrConfig {
    /// Mode: `"triaxial"`, `"prepare_bed"`, or `"blade"`.
    mode: String,
    /// Lock particle rotational degrees of freedom (`omega = 0, torque = 0`),
    /// replicating Obermayr et al. (2011) Section 2.2.3 non-rotational spheres.
    lock_rotation: bool,
    /// Sampling interval (steps) for CSV logging.
    sample_interval: usize,
    /// Output CSV filename relative to `output_dir`.
    output_csv: String,

    // ── Triaxial mode parameters ────────────────────────────────────────────
    /// Target confining stress sigma_3 (Pa) for lateral servo walls.
    sigma3: f64,
    /// Step at which axial shearing begins (after isotropic consolidation).
    shear_start_step: usize,
    /// Constant downward axial velocity of the top platen during shearing (m/s).
    axial_speed: f64,

    // ── Prepare-bed mode parameters ─────────────────────────────────────────
    /// Target free-surface height z_surface (m); particles above `z_surface - r`
    /// are trimmed when exporting the leveled bed.
    z_surface: f64,
    /// Box X dimension (m) for bulk density calculation.
    box_lx: f64,
    /// Box Y dimension (m) for bulk density calculation.
    box_ly: f64,

    // ── Blade mode parameters ───────────────────────────────────────────────
    /// Initial X position of the blade's bottom-front edge (m).
    blade_x0: f64,
    /// Blade center Y position (m).
    blade_yc: f64,
    /// Blade width w (m).
    blade_width: f64,
    /// Cutting depth z below `z_surface` (m).
    cutting_depth: f64,
    /// Total blade height above bottom edge (m).
    blade_height: f64,
    /// Blade plate thickness behind front face (m).
    blade_thickness: f64,
    /// Rake angle alpha in degrees (90.0 = vertical blade, <90 = forward-tilted).
    rake_angle_deg: f64,
    /// Blade horizontal translation speed in +x (m/s).
    blade_speed: f64,
    /// Step at which blade starts translating (allows brief settling after load).
    blade_start_step: usize,
    /// Soil-blade sliding friction coefficient mu_blade.
    blade_friction: f64,
    /// Blade normal stiffness kn (N/m) for Hooke mode (0 = inherit particle kn).
    blade_kn: f64,
    /// Blade tangential stiffness kt (N/m) for Hooke mode (0 = kn / 1.2).
    blade_kt: f64,
    /// Blade restitution coefficient for damping (0 = inherit particle beta).
    blade_restitution: f64,
}

impl Default for ObermayrConfig {
    fn default() -> Self {
        Self {
            mode: "blade".to_string(),
            lock_rotation: true,
            sample_interval: 200,
            output_csv: "results.csv".to_string(),
            sigma3: 2000.0,
            shear_start_step: 5000,
            axial_speed: 0.02,
            z_surface: 0.095,
            box_lx: 0.30,
            box_ly: 0.30,
            blade_x0: 0.04,
            blade_yc: 0.15,
            blade_width: 0.10,
            cutting_depth: 0.04,
            blade_height: 0.12,
            blade_thickness: 0.004,
            rake_angle_deg: 90.0,
            blade_speed: 0.05,
            blade_start_step: 500,
            blade_friction: 0.30,
            blade_kn: 0.0,
            blade_kt: 0.0,
            blade_restitution: 0.939,
        }
    }
}

/// Runtime state for the finite-plate moving bulldozer blade.
struct BladeState {
    /// Current X position of the blade's bottom-front edge (m).
    x_pos: f64,
    /// Current horizontal velocity (m/s).
    vx: f64,
    /// Per-atom tangential spring history keyed by atom tag.
    tangential_springs: HashMap<u32, ([f64; 3], bool)>,
    /// Local-rank accumulated reaction force on the blade `[fx, fy, fz]` (N).
    local_force: [f64; 3],
    /// Local-rank contact count this step.
    local_contacts: usize,
    /// Running window accumulator for smoother sampling between CSV writes.
    accum_fx: f64,
    accum_fy: f64,
    accum_fz: f64,
    accum_contacts: f64,
    accum_samples: usize,
    /// Output CSV file handle (rank 0 only).
    csv: Option<fs::File>,
}

impl BladeState {
    fn new(x0: f64) -> Self {
        Self {
            x_pos: x0,
            vx: 0.0,
            tangential_springs: HashMap::new(),
            local_force: [0.0; 3],
            local_contacts: 0,
            accum_fx: 0.0,
            accum_fy: 0.0,
            accum_fz: 0.0,
            accum_contacts: 0.0,
            accum_samples: 0,
            csv: None,
        }
    }
}

/// Runtime state for triaxial cell monitoring.
struct TriaxialState {
    /// Initial specimen dimensions recorded at `shear_start_step`.
    h0: Option<f64>,
    lx0: Option<f64>,
    ly0: Option<f64>,
    /// Peak observed stress ratio and friction angle.
    peak_ratio: f64,
    peak_phi_deg: f64,
    /// Output CSV file handle (rank 0 only).
    csv: Option<fs::File>,
}

impl TriaxialState {
    fn new() -> Self {
        Self {
            h0: None,
            lx0: None,
            ly0: None,
            peak_ratio: 1.0,
            peak_phi_deg: 0.0,
            csv: None,
        }
    }
}

/// Flag to ensure bed export runs once at the final step.
struct BedExportState {
    exported: bool,
}

#[inline]
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn setup_obermayr(
    config: Res<Config>,
    mut cfg: ResMut<ObermayrConfig>,
    mut blade: ResMut<BladeState>,
) {
    let parsed = config.section::<ObermayrConfig>("obermayr_blade");
    *cfg = parsed;
    blade.x_pos = cfg.blade_x0;
}

/// Zero particle torques and angular velocities when `lock_rotation = true`
/// (exact Obermayr et al. 2011 Section 2.2.3 non-rotational spheres).
fn lock_particle_rotation(
    cfg: Res<ObermayrConfig>,
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
) {
    if !cfg.lock_rotation {
        return;
    }
    let mut dem = registry.expect_mut::<DemAtom>("lock_particle_rotation");
    let nlocal = atoms.nlocal() as usize;
    for i in 0..nlocal {
        dem.omega[i] = [0.0; 3];
        dem.torque[i] = [0.0; 3];
    }
}

/// Advance the moving bulldozer blade position in `PreInitialIntegration`.
fn blade_move(
    cfg: Res<ObermayrConfig>,
    atoms: Res<Atom>,
    run_state: Res<RunState>,
    mut blade: ResMut<BladeState>,
) {
    if cfg.mode != "blade" {
        return;
    }
    if run_state.total_cycle >= cfg.blade_start_step {
        blade.vx = cfg.blade_speed;
        blade.x_pos += blade.vx * atoms.dt;
    } else {
        blade.vx = 0.0;
    }
}

/// Compute contact forces between all local particles and the finite-plate
/// oriented-bounding-box (OBB) bulldozer blade, accumulating the exact 3D
/// reaction force on the blade.
fn blade_contact_force(
    cfg: Res<ObermayrConfig>,
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    material_table: Res<MaterialTable>,
    mut blade: ResMut<BladeState>,
) {
    if cfg.mode != "blade" {
        return;
    }

    let mut dem = registry.expect_mut::<DemAtom>("blade_contact_force");
    let nlocal = atoms.nlocal() as usize;
    let dt = atoms.dt;

    // Reset per-step force accumulators and mark tangential springs untouched.
    blade.local_force = [0.0; 3];
    blade.local_contacts = 0;
    for entry in blade.tangential_springs.values_mut() {
        entry.1 = false;
    }

    // Blade OBB frame anchored at bottom-front center:
    //   origin O = (x_pos, blade_yc, z_bot)
    //   front outward normal  n_hat = (sin(alpha), 0, cos(alpha))
    //   blade width axis      w_hat = (0, 1, 0)
    //   blade upward tangent  t_hat = (-cos(alpha), 0, sin(alpha))
    // OBB local extents:
    //   u in [-blade_thickness, 0]
    //   v in [-blade_width/2, +blade_width/2]
    //   s in [0, blade_height]
    let alpha = cfg.rake_angle_deg.to_radians();
    let sin_a = alpha.sin();
    let cos_a = alpha.cos();
    let n_hat = [sin_a, 0.0, cos_a];
    let t_hat = [-cos_a, 0.0, sin_a];

    let z_bot = cfg.z_surface - cfg.cutting_depth;
    let ox = blade.x_pos;
    let oy = cfg.blade_yc;
    let oz = z_bot;
    let half_w = 0.5 * cfg.blade_width;
    let thick = cfg.blade_thickness;
    let height = cfg.blade_height;
    let v_blade = [blade.vx, 0.0, 0.0];

    let use_hooke = material_table.contact_model == "hooke";
    let mu_blade = cfg.blade_friction;

    // Precompute damping ratio beta from blade_restitution if provided.
    let e_b = cfg.blade_restitution.clamp(1e-4, 0.999999);
    let ln_e = e_b.ln();
    let beta_hooke = -ln_e / (PI * PI + ln_e * ln_e).sqrt();

    for i in 0..nlocal {
        let px = atoms.pos[i][0] as f64;
        let py = atoms.pos[i][1] as f64;
        let pz = atoms.pos[i][2] as f64;
        let r = dem.radius[i];

        // Quick Y/Z bounding-box reject before projection.
        if py < oy - half_w - r || py > oy + half_w + r {
            continue;
        }
        if pz < oz - thick - r || pz > oz + height + r {
            continue;
        }

        let rx = px - ox;
        let ry = py - oy;
        let rz = pz - oz;

        let u = rx * n_hat[0] + rz * n_hat[2];
        let v = ry;
        let s = rx * t_hat[0] + rz * t_hat[2];

        // Quick local-frame reject.
        if u > r || u < -thick - r || s < -r || s > height + r {
            continue;
        }

        // Closest point on OBB [-thick, 0] x [-half_w, half_w] x [0, height].
        let uc = u.clamp(-thick, 0.0);
        let vc = v.clamp(-half_w, half_w);
        let sc = s.clamp(0.0, height);

        let du = u - uc;
        let dv = v - vc;
        let ds = s - sc;
        let dist2 = du * du + dv * dv + ds * ds;
        if dist2 >= r * r {
            continue;
        }

        // Convert outward normal from local (du, dv, ds) to global (nx, ny, nz).
        let (nx, ny, nz, delta) = if dist2 > 1e-24 {
            let dist = dist2.sqrt();
            let inv = 1.0 / dist;
            let ldu = du * inv;
            let ldv = dv * inv;
            let lds = ds * inv;
            let gx = ldu * n_hat[0] + lds * t_hat[0];
            let gy = ldv;
            let gz = ldu * n_hat[2] + lds * t_hat[2];
            (gx, gy, gz, (r - dist).min(0.5 * r))
        } else {
            // Particle center is inside OBB (rare): push out along front normal.
            (n_hat[0], n_hat[1], n_hat[2], (r - u).min(0.5 * r))
        };

        if delta <= 0.0 {
            continue;
        }

        let mat_i = atoms.atom_type[i] as usize;
        let m_r = atoms.mass[i] as f64;
        let v_rel = [
            atoms.vel[i][0] as f64 - v_blade[0],
            atoms.vel[i][1] as f64 - v_blade[1],
            atoms.vel[i][2] as f64 - v_blade[2],
        ];
        let n_vec = [nx, ny, nz];
        let v_n = dot(v_rel, n_vec);

        let (f_n, k_t, gamma_t) = if use_hooke {
            let kn = if cfg.blade_kn > 0.0 {
                cfg.blade_kn
            } else {
                material_table.kn_ij[mat_i][mat_i]
            };
            let kt = if cfg.blade_kt > 0.0 {
                cfg.blade_kt
            } else {
                kn / 1.2
            };
            let gamma_n = 2.0 * beta_hooke * (kn * m_r).sqrt();
            let fn_raw = (kn * delta - gamma_n * v_n).max(0.0);
            let gt = 2.0 * beta_hooke * (kt * m_r).sqrt();
            (fn_raw, kt, gt)
        } else {
            let e_eff = material_table.e_eff_ij[mat_i][mat_i];
            let g_eff = material_table.g_eff_ij[mat_i][mat_i];
            let beta = material_table.beta_ij[mat_i][mat_i];
            let sdr = (delta * r).sqrt();
            let kn_h = 4.0 / 3.0 * e_eff * sdr;
            let sn_h = 2.0 * e_eff * sdr;
            let f_diss = 2.0 * beta * SQRT_5_6 * (sn_h * m_r).sqrt() * v_n;
            let fn_raw = (kn_h * delta - f_diss).max(0.0);
            let kt_h = 8.0 * g_eff * sdr;
            let gt_h = 2.0 * SQRT_5_6 * beta * (kt_h * m_r).sqrt();
            (fn_raw, kt_h, gt_h)
        };

        let mut fx_p = f_n * nx;
        let mut fy_p = f_n * ny;
        let mut fz_p = f_n * nz;

        // Tangential friction (Mindlin/Hooke incremental spring with Coulomb cap).
        if mu_blade > 0.0 && f_n > 0.0 {
            let omega = if cfg.lock_rotation {
                [0.0; 3]
            } else {
                dem.omega[i]
            };
            let oxn = cross(omega, n_vec);
            let vs = [
                v_rel[0] - r * oxn[0],
                v_rel[1] - r * oxn[1],
                v_rel[2] - r * oxn[2],
            ];
            let vsn = dot(vs, n_vec);
            let vt = [vs[0] - vsn * nx, vs[1] - vsn * ny, vs[2] - vsn * nz];

            let tag = atoms.tag[i];
            let old_s = blade
                .tangential_springs
                .get(&tag)
                .map(|e| e.0)
                .unwrap_or([0.0; 3]);
            let sn = dot(old_s, n_vec);
            let mut s_vec = [
                old_s[0] - sn * nx + vt[0] * dt,
                old_s[1] - sn * ny + vt[1] * dt,
                old_s[2] - sn * nz + vt[2] * dt,
            ];

            let ft_max = mu_blade * f_n;
            let s_mag = dot(s_vec, s_vec).sqrt();
            if k_t * s_mag > ft_max && k_t * s_mag > 1e-30 {
                let c = ft_max / (k_t * s_mag);
                s_vec = [s_vec[0] * c, s_vec[1] * c, s_vec[2] * c];
            }

            let mut ft = [
                -(k_t * s_vec[0] + gamma_t * vt[0]),
                -(k_t * s_vec[1] + gamma_t * vt[1]),
                -(k_t * s_vec[2] + gamma_t * vt[2]),
            ];
            let ft_mag = dot(ft, ft).sqrt();
            if ft_mag > ft_max && ft_mag > 1e-30 {
                let c = ft_max / ft_mag;
                ft = [ft[0] * c, ft[1] * c, ft[2] * c];
            }

            blade.tangential_springs.insert(tag, (s_vec, true));

            fx_p += ft[0];
            fy_p += ft[1];
            fz_p += ft[2];

            if !cfg.lock_rotation {
                let nxf = cross(n_vec, ft);
                dem.torque[i][0] += -r * nxf[0];
                dem.torque[i][1] += -r * nxf[1];
                dem.torque[i][2] += -r * nxf[2];
            }
        }

        // Apply force to particle and equal-and-opposite reaction to blade.
        atoms.force[i][0] += fx_p as Accum;
        atoms.force[i][1] += fy_p as Accum;
        atoms.force[i][2] += fz_p as Accum;

        // Draft force H = reaction force opposing +x motion = +fx_p (force soil exerts
        // in -x direction on blade has magnitude +fx_p).
        blade.local_force[0] += fx_p;
        blade.local_force[1] += fy_p;
        blade.local_force[2] += fz_p;
        blade.local_contacts += 1;
    }

    // Prune ended contacts.
    blade.tangential_springs.retain(|_, v| v.1);
}

/// Record blade draft force vs displacement to CSV.
fn blade_record(
    cfg: Res<ObermayrConfig>,
    atoms: Res<Atom>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut blade: ResMut<BladeState>,
) {
    if cfg.mode != "blade" {
        return;
    }
    let step = run_state.total_cycle;
    if step < cfg.blade_start_step {
        return;
    }

    // Accumulate every step for clean anti-aliased force averages over each sample window.
    blade.accum_fx += blade.local_force[0];
    blade.accum_fy += blade.local_force[1];
    blade.accum_fz += blade.local_force[2];
    blade.accum_contacts += blade.local_contacts as f64;
    blade.accum_samples += 1;

    let interval = cfg.sample_interval.max(1);
    let rel_step = step - cfg.blade_start_step;
    let total_steps: usize = run_state.cycle_remaining.iter().map(|&r| r as usize).sum();
    let is_final = step + 1 >= total_steps;
    if rel_step % interval != 0 && !is_final {
        return;
    }

    let n = blade.accum_samples.max(1) as f64;
    let global_fx = comm.all_reduce_sum_f64(blade.accum_fx / n);
    let global_fy = comm.all_reduce_sum_f64(blade.accum_fy / n);
    let global_fz = comm.all_reduce_sum_f64(blade.accum_fz / n);
    let global_contacts = comm.all_reduce_sum_f64(blade.accum_contacts / n);

    blade.accum_fx = 0.0;
    blade.accum_fy = 0.0;
    blade.accum_fz = 0.0;
    blade.accum_contacts = 0.0;
    blade.accum_samples = 0;

    if comm.rank() == 0 {
        if blade.csv.is_none() {
            let out_dir = input
                .output_dir
                .clone()
                .unwrap_or_else(|| "examples/bench_obermayr2011_blade/out".to_string());
            fs::create_dir_all(&out_dir).ok();
            let path = format!("{}/{}", out_dir, cfg.output_csv);
            let mut f = fs::File::create(&path)
                .unwrap_or_else(|e| panic!("Cannot create {}: {}", path, e));
            writeln!(f, "step,time,x_disp,fx,fy,fz,n_contacts").unwrap();
            blade.csv = Some(f);
        }
        let x_disp = blade.x_pos - cfg.blade_x0;
        let t = (rel_step as f64) * atoms.dt;
        if let Some(f) = blade.csv.as_mut() {
            writeln!(
                f,
                "{},{:.8e},{:.8e},{:.8e},{:.8e},{:.8e},{:.2}",
                step, t, x_disp, global_fx, global_fy, global_fz, global_contacts
            )
            .unwrap();
        }
    }
}

/// Update servo wall target forces in triaxial mode to maintain constant
/// confining stress `sigma3`, and switch top platen to constant axial speed
/// at `shear_start_step`.
fn triaxial_control(
    cfg: Res<ObermayrConfig>,
    run_state: Res<RunState>,
    mut walls: ResMut<Walls>,
) {
    if cfg.mode != "triaxial" {
        return;
    }
    let find_pos = |name: &str, axis: usize| -> Option<f64> {
        walls.planes.iter().find(|w| w.name.as_deref() == Some(name)).map(|w| match axis {
            0 => w.point_x,
            1 => w.point_y,
            _ => w.point_z,
        })
    };
    let (Some(x_lo), Some(x_hi), Some(y_lo), Some(y_hi), Some(z_lo), Some(z_hi)) = (
        find_pos("x_lo", 0),
        find_pos("x_hi", 0),
        find_pos("y_lo", 1),
        find_pos("y_hi", 1),
        find_pos("z_lo", 2),
        find_pos("z_hi", 2),
    ) else {
        return;
    };

    let lx = (x_hi - x_lo).max(1e-6);
    let ly = (y_hi - y_lo).max(1e-6);
    let lz = (z_hi - z_lo).max(1e-6);

    let area_x = ly * lz;
    let area_y = lx * lz;
    let area_z = lx * ly;
    let shearing = run_state.total_cycle >= cfg.shear_start_step;

    for wall in &mut walls.planes {
        match wall.name.as_deref() {
            Some("x_lo") | Some("x_hi") => {
                if let WallMotion::Servo { target_force, .. } = &mut wall.motion {
                    *target_force = cfg.sigma3 * area_x;
                }
            }
            Some("y_lo") | Some("y_hi") => {
                if let WallMotion::Servo { target_force, .. } = &mut wall.motion {
                    *target_force = cfg.sigma3 * area_y;
                }
            }
            Some("z_hi") => {
                if shearing {
                    wall.motion = WallMotion::ConstantVelocity;
                    wall.velocity = [0.0, 0.0, -cfg.axial_speed.abs()];
                } else if let WallMotion::Servo { target_force, .. } = &mut wall.motion {
                    *target_force = cfg.sigma3 * area_z;
                }
            }
            _ => {}
        }
    }
}

/// Record triaxial stress-strain and internal friction angle `phi`.
fn triaxial_record(
    cfg: Res<ObermayrConfig>,
    atoms: Res<Atom>,
    walls: Res<Walls>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut tri: ResMut<TriaxialState>,
) {
    if cfg.mode != "triaxial" {
        return;
    }
    let step = run_state.total_cycle;
    if step < cfg.shear_start_step {
        return;
    }

    let get_wall = |name: &str| walls.planes.iter().find(|w| w.name.as_deref() == Some(name));
    let (Some(wx0), Some(wx1), Some(wy0), Some(wy1), Some(wz0), Some(wz1)) = (
        get_wall("x_lo"),
        get_wall("x_hi"),
        get_wall("y_lo"),
        get_wall("y_hi"),
        get_wall("z_lo"),
        get_wall("z_hi"),
    ) else {
        return;
    };

    let lx = (wx1.point_x - wx0.point_x).max(1e-6);
    let ly = (wy1.point_y - wy0.point_y).max(1e-6);
    let lz = (wz1.point_z - wz0.point_z).max(1e-6);

    if tri.h0.is_none() {
        tri.h0 = Some(lz);
        tri.lx0 = Some(lx);
        tri.ly0 = Some(ly);
    }

    let interval = cfg.sample_interval.max(1);
    let rel_step = step - cfg.shear_start_step;
    let total_steps: usize = run_state.cycle_remaining.iter().map(|&r| r as usize).sum();
    let is_final = step + 1 >= total_steps;
    if rel_step % interval != 0 && !is_final {
        return;
    }

    let f_top = comm.all_reduce_sum_f64(wz1.force_accumulator.abs());
    let f_bot = comm.all_reduce_sum_f64(wz0.force_accumulator.abs());
    let f_x = 0.5
        * (comm.all_reduce_sum_f64(wx0.force_accumulator.abs())
            + comm.all_reduce_sum_f64(wx1.force_accumulator.abs()));
    let f_y = 0.5
        * (comm.all_reduce_sum_f64(wy0.force_accumulator.abs())
            + comm.all_reduce_sum_f64(wy1.force_accumulator.abs()));

    let sigma1 = 0.5 * (f_top + f_bot) / (lx * ly);
    let sigma3_meas = 0.5 * (f_x / (ly * lz) + f_y / (lx * lz));
    let ratio = if sigma3_meas > 1e-9 {
        sigma1 / sigma3_meas
    } else {
        1.0
    };
    let sin_phi = ((sigma1 - sigma3_meas) / (sigma1 + sigma3_meas).max(1e-9)).clamp(-1.0, 1.0);
    let phi_deg = sin_phi.asin().to_degrees();

    let h0 = tri.h0.unwrap();
    let lx0 = tri.lx0.unwrap();
    let ly0 = tri.ly0.unwrap();
    let eps1 = (h0 - lz) / h0;
    let eps3_x = (lx0 - lx) / lx0;
    let eps3_y = (ly0 - ly) / ly0;
    let eps_v = (lx * ly * lz - lx0 * ly0 * h0) / (lx0 * ly0 * h0);

    if eps1 >= 0.005 && ratio > tri.peak_ratio {
        tri.peak_ratio = ratio;
        tri.peak_phi_deg = phi_deg;
    }

    if comm.rank() == 0 {
        if tri.csv.is_none() {
            let out_dir = input
                .output_dir
                .clone()
                .unwrap_or_else(|| "examples/bench_obermayr2011_blade/out".to_string());
            fs::create_dir_all(&out_dir).ok();
            let path = format!("{}/{}", out_dir, cfg.output_csv);
            let mut f = fs::File::create(&path)
                .unwrap_or_else(|e| panic!("Cannot create {}: {}", path, e));
            writeln!(
                f,
                "step,time,eps1,eps3_x,eps3_y,eps_v,sigma1,sigma3,ratio_s1_s3,phi_deg"
            )
            .unwrap();
            tri.csv = Some(f);
        }
        let t = (rel_step as f64) * atoms.dt;
        if let Some(f) = tri.csv.as_mut() {
            writeln!(
                f,
                "{},{:.8e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6},{:.4}",
                step, t, eps1, eps3_x, eps3_y, eps_v, sigma1, sigma3_meas, ratio, phi_deg
            )
            .unwrap();
        }
        if is_final {
            println!(
                "TRIAXIAL_SUMMARY peak_ratio={:.4} peak_phi_deg={:.2} h0={:.5} lx0={:.5} ly0={:.5}",
                tri.peak_ratio, tri.peak_phi_deg, h0, lx0, ly0
            );
        }
    }
}

/// Export leveled settled bed to `bed.csv` at the final step of `prepare_bed`.
fn export_settled_bed(
    cfg: Res<ObermayrConfig>,
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut state: ResMut<BedExportState>,
) {
    if cfg.mode != "prepare_bed" || state.exported {
        return;
    }
    let total_steps: usize = run_state.cycle_remaining.iter().map(|&r| r as usize).sum();
    if run_state.total_cycle + 1 < total_steps {
        return;
    }
    state.exported = true;

    let dem = registry.expect::<DemAtom>("export_settled_bed");
    let nlocal = atoms.nlocal() as usize;

    let out_dir = input
        .output_dir
        .clone()
        .unwrap_or_else(|| "examples/bench_obermayr2011_blade/out".to_string());
    if comm.rank() == 0 {
        fs::create_dir_all(&out_dir).ok();
    }

    // In single-rank mode (standard for bed prep or rank 0 gather), write directly.
    // For multi-rank, each rank writes a shard or we expect prepare_bed on 1 rank.
    let path = if comm.size() == 1 {
        format!("{}/{}", out_dir, cfg.output_csv)
    } else {
        format!("{}/{}.rank{}", out_dir, cfg.output_csv, comm.rank())
    };
    let mut f = fs::File::create(&path).unwrap_or_else(|e| panic!("Cannot create {}: {}", path, e));
    if comm.rank() == 0 {
        writeln!(f, "x,y,z,radius").unwrap();
    }

    let mut kept = 0usize;
    let mut total_mass = 0.0f64;
    let mut total_vol = 0.0f64;
    for i in 0..nlocal {
        let x = atoms.pos[i][0] as f64;
        let y = atoms.pos[i][1] as f64;
        let z = atoms.pos[i][2] as f64;
        let r = dem.radius[i];
        // Trim particles protruding above z_surface to form a flat level bed.
        if z + r <= cfg.z_surface + 0.25 * r && z >= 0.0 {
            writeln!(f, "{:.8e},{:.8e},{:.8e},{:.8e}", x, y, z, r).unwrap();
            kept += 1;
            total_mass += atoms.mass[i] as f64;
            total_vol += (4.0 / 3.0) * PI * r * r * r;
        }
    }

    let global_kept = comm.all_reduce_sum_f64(kept as f64) as usize;
    let global_mass = comm.all_reduce_sum_f64(total_mass);
    let global_vol = comm.all_reduce_sum_f64(total_vol);
    let box_vol = cfg.box_lx * cfg.box_ly * cfg.z_surface;
    let bulk_density = global_mass / box_vol;
    let packing_frac = global_vol / box_vol;

    if comm.rank() == 0 {
        println!(
            "BED_SUMMARY kept={} bulk_density={:.2} packing_frac={:.4} z_surface={:.4}",
            global_kept, bulk_density, packing_frac, cfg.z_surface
        );
    }
}

fn main() {
    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(WallPlugin);

    app.add_resource(ObermayrConfig::default());
    app.add_resource(BladeState::new(0.04));
    app.add_resource(TriaxialState::new());
    app.add_resource(BedExportState { exported: false });

    app.add_setup_system(setup_obermayr, ScheduleSetupSet::Setup);

    // Move blade before integration (same slot as wall_move).
    app.add_update_system(blade_move, ParticleSimScheduleSet::PreInitialIntegration);
    // Servo control for triaxial walls before wall_move.
    app.add_update_system(triaxial_control, ParticleSimScheduleSet::PreInitialIntegration);
    // Apply blade contact forces during Force stage.
    app.add_update_system(blade_contact_force, ParticleSimScheduleSet::Force);
    // Lock particle rotation after forces and after integration.
    app.add_update_system(lock_particle_rotation, ParticleSimScheduleSet::PostForce);
    app.add_update_system(
        lock_particle_rotation,
        ParticleSimScheduleSet::PostFinalIntegration,
    );
    // Recorders and bed export at end of step.
    app.add_update_system(blade_record, ParticleSimScheduleSet::PostFinalIntegration);
    app.add_update_system(triaxial_record, ParticleSimScheduleSet::PostFinalIntegration);
    app.add_update_system(export_settled_bed, ParticleSimScheduleSet::PostFinalIntegration);

    app.start();
}
