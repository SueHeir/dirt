//! LAMMPS GRANULAR / RIGID / BPM live head-to-head parity & MPI scaling benchmark.
//!
//! Single unified DIRT binary supporting all three canonical head-to-head cases
//! against local LAMMPS (`/home/suehr/.local/bin/lmp`):
//!
//! 1. `granular_pour` — Hertz–Tsuji–Mindlin granular pour and packing under gravity
//!    (`GranularDefaultPlugins` + `GravityPlugin` + `WallPlugin`).
//! 2. `rotating_drum` — Rotating cylindrical drum filled with non-overlapping
//!    multi-sphere rigid clumps (`GranularDefaultPlugins` + `GravityPlugin` +
//!    `ClumpPlugin` + `RotatingDrumWallPlugin` with MPI-migrating spring history).
//! 3. `bpm_tension` — Bonded-particle uniaxial tension and brittle fracture
//!    (`GranularDefaultPlugins` + `FixesPlugin` + `DemBondPlugin`).
//!
//! For each case, the binary writes:
//! - `<output.dir>/perf.csv`: wall time and atom-steps/sec over the timed run window
//!   (synchronized with `comm.barrier()` on step 0 and the final step, matching
//!   LAMMPS's `Loop time` window).
//! - `<output.dir>/trace.csv` (when `benchmark.record_every > 0`): MPI-reduced
//!   physical observables for head-to-head physics parity verification.

use dirt_atom::{damping_mass, BodyMass, DemAtom, MaterialTable, SQRT_5_6};
use dirt_clump::{insert_clump, ClumpRegistry, MultisphereBodyStore};
use dirt_core::dirt_fixes::FixesPlugin;
use dirt_core::prelude::*;
use dirt_core::soil_core::{register_atom_data, BondStore};
use dirt_schedule::{BOND_FORCE, CLUMP_INSERT};
use serde::Deserialize;
use soil_derive::AtomData;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write as IoWrite};
use std::time::Instant;

// ── Benchmark configuration ([benchmark] in TOML) ───────────────────────────

#[derive(Clone, Deserialize)]
struct BenchConfig {
    /// One of: "granular_pour", "rotating_drum", "bpm_tension".
    mode: String,
    /// Write physics trace every N steps (0 disables trace I/O for pure timing runs).
    #[serde(default)]
    record_every: usize,
    /// Path to clump initial-state CSV (x,y,z,vx,vy,vz) for `rotating_drum`.
    #[serde(default)]
    clump_csv: Option<String>,
    /// Clump definition name in `[[clump.definitions]]` for `rotating_drum`.
    #[serde(default)]
    clump_def: Option<String>,
    /// Clump material name in `[[dem.materials]]` for `rotating_drum`.
    #[serde(default)]
    clump_material: Option<String>,
    /// Clump density (kg/m^3) for `rotating_drum`.
    #[serde(default = "default_density")]
    clump_density: f64,
    /// Rotating drum cylinder radius (m) centered at (0, 0) along z.
    #[serde(default)]
    drum_radius: f64,
    /// Rotating drum angular velocity about +z (rad/s).
    #[serde(default)]
    drum_omega: f64,
    /// Rotating drum wall material name.
    #[serde(default)]
    drum_material: Option<String>,
    /// BPM tension initial specimen gauge length L0 (m).
    #[serde(default)]
    bpm_length0: f64,
    /// BPM tension pulling velocity (m/s).
    #[serde(default)]
    bpm_pull_vel: f64,
    /// BPM tension left-grip x cutoff (atoms with x <= bpm_left_x_cut are left grip).
    #[serde(default)]
    bpm_left_x_cut: f64,
}

fn default_density() -> f64 {
    2500.0
}

impl BenchConfig {
    fn from_argv() -> Self {
        let args: Vec<String> = std::env::args().collect();
        let cfg_path = args
            .get(1)
            .map(String::as_str)
            .expect("usage: bench_lammps_head_to_head <config.toml>");
        let text = fs::read_to_string(cfg_path)
            .unwrap_or_else(|e| panic!("cannot read config {cfg_path}: {e}"));
        let value: toml::Value = text
            .parse()
            .unwrap_or_else(|e| panic!("cannot parse config {cfg_path}: {e}"));
        let table = value
            .get("benchmark")
            .unwrap_or_else(|| panic!("{cfg_path} must contain [benchmark]"));
        table
            .clone()
            .try_into()
            .unwrap_or_else(|e| panic!("invalid [benchmark] in {cfg_path}: {e}"))
    }
}

// ── Per-atom MPI-migrating tangential spring for rotating drum wall ─────────

#[derive(AtomData, Default)]
struct DrumSpring {
    pub s: Vec<[f64; 3]>,
}

// ── Resources for timing, diagnostics, and BPM grip force capture ───────────

struct BenchState {
    cfg: BenchConfig,
    t0: Option<Instant>,
    n_atoms_start: f64,
    n_bonds_init: Option<f64>,
    trace_writer: Option<BufWriter<File>>,
    grip_force_x_local: f64,
}

impl BenchState {
    fn new(cfg: BenchConfig) -> Self {
        Self {
            cfg,
            t0: None,
            n_atoms_start: 0.0,
            n_bonds_init: None,
            trace_writer: None,
            grip_force_x_local: 0.0,
        }
    }
}

// ── Main entry point ────────────────────────────────────────────────────────

fn main() {
    let cfg = BenchConfig::from_argv();
    let mode = cfg.mode.clone();

    let mut app = App::new();
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins);

    match mode.as_str() {
        "granular_pour" => {
            app.add_plugins(GravityPlugin).add_plugins(WallPlugin);
        }
        "rotating_drum" => {
            register_atom_data!(&mut app, DrumSpring::default());
            app.add_plugins(GravityPlugin).add_plugins(ClumpPlugin);
            app.add_setup_system(
                insert_clumps_from_csv.after(CLUMP_INSERT),
                ScheduleSetupSet::Setup,
            );
            app.add_update_system(rotating_drum_wall_force, ParticleSimScheduleSet::Force);
        }
        "bpm_tension" => {
            app.add_plugins(FixesPlugin).add_plugins(DemBondPlugin);
            app.add_update_system(
                capture_bpm_grip_force.after(BOND_FORCE),
                ParticleSimScheduleSet::Force,
            );
        }
        other => panic!("unsupported [benchmark].mode = '{other}'"),
    }

    app.add_resource(BenchState::new(cfg));
    app.add_update_system(
        start_timer_on_step_zero,
        ParticleSimScheduleSet::PreInitialIntegration,
    );
    app.add_update_system(
        record_step_and_perf,
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.start();
}

// ── Case 2: Deterministic MPI-local CSV clump insertion ──────────────────────

fn insert_clumps_from_csv(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    mut body_store: ResMut<MultisphereBodyStore>,
    clump_registry: Res<ClumpRegistry>,
    material_table: Res<MaterialTable>,
    domain: Res<Domain>,
    comm: Res<CommResource>,
    state: Res<BenchState>,
) {
    let csv_path = match state.cfg.clump_csv.as_deref() {
        Some(p) => p,
        None => return,
    };
    let def_name = state
        .cfg
        .clump_def
        .as_deref()
        .expect("[benchmark].clump_def required");
    let mat_name = state
        .cfg
        .clump_material
        .as_deref()
        .expect("[benchmark].clump_material required");
    let def = clump_registry
        .find(def_name)
        .unwrap_or_else(|| panic!("clump definition '{def_name}' not found"));
    let mat_idx = material_table
        .names
        .iter()
        .position(|n| n == mat_name)
        .unwrap_or_else(|| panic!("material '{mat_name}' not found")) as u32;
    let density = state.cfg.clump_density;
    let n_sub = def.spheres.len() as u32;

    let file = File::open(csv_path)
        .unwrap_or_else(|e| panic!("cannot open clump_csv '{csv_path}': {e}"));
    let reader = BufReader::new(file);
    let mut clump_idx: u32 = 0;
    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res.expect("read clump CSV line");
        let trimmed = line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('#')
            || (line_idx == 0 && trimmed.starts_with('x'))
        {
            continue;
        }
        let cols: Vec<f64> = trimmed
            .split(',')
            .map(|s| s.trim().parse::<f64>().expect("parse float in clump CSV"))
            .collect();
        assert!(
            cols.len() >= 6,
            "clump CSV row must have x,y,z,vx,vy,vz (got {})",
            cols.len()
        );
        let com = [cols[0], cols[1], cols[2]];
        let clump_id = clump_idx + 1;

        // Owner check: each rank inserts only clumps whose COM falls in its subdomain.
        let owned = (0..3).all(|d| {
            let lo = domain.sub_domain_low[d];
            let hi = domain.sub_domain_high[d];
            let at_upper = (hi - domain.boundaries_high[d]).abs() < 1e-12;
            com[d] >= lo && (com[d] < hi || (at_upper && com[d] <= hi))
        });

        if owned {
            let start = atoms.nlocal() as usize;
            insert_clump(
                &mut atoms,
                &registry,
                &mut body_store,
                def,
                com,
                [cols[3], cols[4], cols[5]],
                density,
                mat_idx,
                clump_id,
            );
            // Assign globally unique, decomposition-independent sub-sphere tags.
            let body = body_store.bodies.last_mut().expect("clump body pushed");
            for si in 0..n_sub as usize {
                let gtag = clump_idx * n_sub + si as u32 + 1;
                atoms.tag[start + si] = gtag;
                body.sub_sphere_tags[si] = gtag;
            }
        }
        clump_idx += 1;
    }

    let total_atoms = comm.all_reduce_sum_f64(atoms.nlocal() as f64) as u64;
    atoms.set_global_natoms(total_atoms);
}

// ── Case 2: Rotating cylindrical drum wall (Hertz–Tsuji + Mindlin history) ──

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn rotating_drum_wall_force(
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    material_table: Res<MaterialTable>,
    state: Res<BenchState>,
) {
    let r_drum = state.cfg.drum_radius;
    if r_drum <= 0.0 {
        return;
    }
    let omega_z = state.cfg.drum_omega;
    let wall_mat = state
        .cfg
        .drum_material
        .as_deref()
        .and_then(|name| material_table.names.iter().position(|n| n == name))
        .unwrap_or(0);

    let dt = atoms.dt;
    let nlocal = atoms.nlocal() as usize;
    let mut dem = registry.expect_mut::<DemAtom>("rotating_drum_wall_force");
    let bodies = registry.get::<BodyMass>();
    let mut spring = registry.expect_mut::<DrumSpring>("rotating_drum_wall_force");
    if spring.s.len() < nlocal {
        spring.s.resize(nlocal, [0.0; 3]);
    }

    for i in 0..nlocal {
        let px = atoms.pos[i][0] as f64;
        let py = atoms.pos[i][1] as f64;
        let radius = dem.radius[i];
        let radial = (px * px + py * py).sqrt();
        if radial < 1e-30 {
            spring.s[i] = [0.0; 3];
            continue;
        }
        let gap = r_drum - radial;
        let delta = radius - gap;
        if delta <= 0.0 {
            spring.s[i] = [0.0; 3];
            continue;
        }
        let delta = delta.min(0.5 * radius);

        let inv_r = 1.0 / radial;
        let nx = -px * inv_r;
        let ny = -py * inv_r;
        let nz = 0.0;
        let n = [nx, ny, nz];

        // Wall surface velocity at contact point: omega_z * k_hat x (R_drum * r_hat)
        let scale = r_drum * inv_r;
        let v_wall = [-omega_z * py * scale, omega_z * px * scale, 0.0];
        let v_rel = [
            atoms.vel[i][0] as f64 - v_wall[0],
            atoms.vel[i][1] as f64 - v_wall[1],
            atoms.vel[i][2] as f64 - v_wall[2],
        ];

        let mat_i = atoms.atom_type[i] as usize;
        let m_r = damping_mass(&atoms, bodies.as_deref(), i);
        let e_eff = material_table.e_eff_ij[mat_i][wall_mat];
        let g_eff = material_table.g_eff_ij[mat_i][wall_mat];
        let beta = material_table.beta_ij[mat_i][wall_mat];
        let mu = material_table.friction_ij[mat_i][wall_mat];

        // Hertz–Tsuji normal force (matches dirt_wall & LAMMPS hertz/material tsuji)
        let v_n = v_rel[0] * nx + v_rel[1] * ny + v_rel[2] * nz;
        let sdr = (delta * radius).sqrt();
        let k_n = (4.0 / 3.0) * e_eff * sdr;
        let s_n = 2.0 * e_eff * sdr;
        let f_diss = 2.0 * beta * SQRT_5_6 * (s_n * m_r).sqrt() * v_n;
        let mut f_net = k_n * delta - f_diss;
        if material_table.limit_damping {
            f_net = f_net.max(0.0);
        }

        atoms.force[i][0] += (f_net * nx) as Accum;
        atoms.force[i][1] += (f_net * ny) as Accum;
        atoms.force[i][2] += (f_net * nz) as Accum;

        // Mindlin tangential force with Coulomb cap and spring history
        if mu > 0.0 {
            let oxn = cross3(dem.omega[i], n);
            let vs = [
                v_rel[0] - radius * oxn[0],
                v_rel[1] - radius * oxn[1],
                v_rel[2] - radius * oxn[2],
            ];
            let vsn = vs[0] * nx + vs[1] * ny + vs[2] * nz;
            let vt = [vs[0] - vsn * nx, vs[1] - vsn * ny, vs[2] - vsn * nz];

            let k_t = 8.0 * g_eff * sdr;
            let mut s = spring.s[i];
            let sn = s[0] * nx + s[1] * ny + s[2] * nz;
            s = [
                s[0] - sn * nx + vt[0] * dt,
                s[1] - sn * ny + vt[1] * dt,
                s[2] - sn * nz + vt[2] * dt,
            ];

            let ft_max = mu * f_net.abs();
            let s_mag = (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]).sqrt();
            if k_t * s_mag > ft_max && k_t * s_mag > 1e-30 {
                let c = ft_max / (k_t * s_mag);
                s = [s[0] * c, s[1] * c, s[2] * c];
            }

            let gamma_t = 2.0 * SQRT_5_6 * beta * (k_t * m_r).sqrt();
            let mut ft = [
                -(k_t * s[0] + gamma_t * vt[0]),
                -(k_t * s[1] + gamma_t * vt[1]),
                -(k_t * s[2] + gamma_t * vt[2]),
            ];
            let ft_mag = (ft[0] * ft[0] + ft[1] * ft[1] + ft[2] * ft[2]).sqrt();
            if ft_mag > ft_max && ft_mag > 1e-30 {
                let c = ft_max / ft_mag;
                ft = [ft[0] * c, ft[1] * c, ft[2] * c];
            }

            let nxf = cross3(n, ft);
            atoms.force[i][0] += ft[0] as Accum;
            atoms.force[i][1] += ft[1] as Accum;
            atoms.force[i][2] += ft[2] as Accum;
            dem.torque[i][0] += -radius * nxf[0];
            dem.torque[i][1] += -radius * nxf[1];
            dem.torque[i][2] += -radius * nxf[2];
            spring.s[i] = s;
        }
    }
}

// ── Case 3: Capture reaction force on left grip before freeze zeroes it ─────

fn capture_bpm_grip_force(atoms: Res<Atom>, mut state: ResMut<BenchState>) {
    let x_cut = state.cfg.bpm_left_x_cut;
    let nlocal = atoms.nlocal() as usize;
    let mut fx_sum = 0.0_f64;
    for i in 0..nlocal {
        if (atoms.pos[i][0] as f64) <= x_cut {
            fx_sum += atoms.force[i][0] as f64;
        }
    }
    state.grip_force_x_local = fx_sum;
}

// ── Timing & physics trace systems ──────────────────────────────────────────

fn start_timer_on_step_zero(
    atoms: Res<Atom>,
    comm: Res<CommResource>,
    mut state: ResMut<BenchState>,
) {
    if state.t0.is_some() {
        return;
    }
    let n_global = comm.all_reduce_sum_f64(atoms.nlocal() as f64);
    comm.barrier();
    state.n_atoms_start = n_global;
    state.t0 = Some(Instant::now());
}

fn record_step_and_perf(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
    mut state: ResMut<BenchState>,
) {
    let step = run_state.total_cycle + 1;
    let total_steps: usize = run_state.cycle_remaining.iter().map(|&r| r as usize).sum();
    let steps_left: usize = run_state
        .cycle_remaining
        .iter()
        .zip(run_state.cycle_count.iter())
        .map(|(&target, &done)| (target as usize).saturating_sub(done as usize))
        .sum();
    let is_end = steps_left <= 1;

    let record_every = state.cfg.record_every;
    let do_trace = record_every > 0 && (step == 1 || step % record_every == 0 || is_end);

    if do_trace {
        let t = step as f64 * atoms.dt;
        let nlocal = atoms.nlocal() as usize;
        let dem = registry.expect::<DemAtom>("record_step_and_perf");

        let mut ke_trans_loc = 0.0_f64;
        let mut ke_rot_loc = 0.0_f64;
        for i in 0..nlocal {
            let m = atoms.mass[i] as f64;
            let v = atoms.vel[i];
            ke_trans_loc += 0.5 * m * ((v[0] as f64).powi(2) + (v[1] as f64).powi(2) + (v[2] as f64).powi(2));
            let r = dem.radius[i];
            let moi = 0.4 * m * r * r;
            let w = dem.omega[i];
            ke_rot_loc += 0.5 * moi * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
        }

        let n_global = comm.all_reduce_sum_f64(nlocal as f64);
        let ke_trans = comm.all_reduce_sum_f64(ke_trans_loc);
        let ke_rot = comm.all_reduce_sum_f64(ke_rot_loc);

        // Ensure trace CSV is open on rank 0
        if comm.rank() == 0 && state.trace_writer.is_none() {
            let out_dir = input.output_dir.clone().unwrap_or_else(|| ".".to_string());
            fs::create_dir_all(&out_dir).ok();
            let path = format!("{out_dir}/trace.csv");
            let mut w = BufWriter::new(
                File::create(&path).unwrap_or_else(|e| panic!("cannot create {path}: {e}")),
            );
            match state.cfg.mode.as_str() {
                "granular_pour" => {
                    writeln!(w, "step,t,n_atoms,z_mean,z_max,ke_trans,ke_rot,pe_grav").unwrap();
                }
                "rotating_drum" => {
                    writeln!(w, "step,t,n_atoms,com_x,com_y,angle_deg,ke_trans,ke_rot").unwrap();
                }
                "bpm_tension" => {
                    writeln!(
                        w,
                        "step,t,n_atoms,n_bonds_active,n_bonds_broken,strain,force_x_pull,ke_trans"
                    )
                    .unwrap();
                }
                _ => {}
            }
            state.trace_writer = Some(w);
        }

        match state.cfg.mode.as_str() {
            "granular_pour" => {
                let mut z_sum_loc = 0.0_f64;
                let mut z_max_loc = f64::NEG_INFINITY;
                let mut pe_loc = 0.0_f64;
                for i in 0..nlocal {
                    let z = atoms.pos[i][2] as f64;
                    let m = atoms.mass[i] as f64;
                    z_sum_loc += z;
                    if z > z_max_loc {
                        z_max_loc = z;
                    }
                    pe_loc += m * 9.81 * z;
                }
                let z_sum = comm.all_reduce_sum_f64(z_sum_loc);
                let z_max = -comm.all_reduce_min_f64(-z_max_loc);
                let pe_grav = comm.all_reduce_sum_f64(pe_loc);
                if let Some(w) = state.trace_writer.as_mut() {
                    let z_mean = if n_global > 0.0 { z_sum / n_global } else { 0.0 };
                    writeln!(
                        w,
                        "{step},{t:.8e},{n_global:.0},{z_mean:.8e},{z_max:.8e},{ke_trans:.8e},{ke_rot:.8e},{pe_grav:.8e}"
                    )
                    .unwrap();
                }
            }
            "rotating_drum" => {
                let mut mx_loc = 0.0_f64;
                let mut my_loc = 0.0_f64;
                let mut m_loc = 0.0_f64;
                for i in 0..nlocal {
                    let m = atoms.mass[i] as f64;
                    mx_loc += m * atoms.pos[i][0] as f64;
                    my_loc += m * atoms.pos[i][1] as f64;
                    m_loc += m;
                }
                let mx = comm.all_reduce_sum_f64(mx_loc);
                let my = comm.all_reduce_sum_f64(my_loc);
                let mtot = comm.all_reduce_sum_f64(m_loc);
                if let Some(w) = state.trace_writer.as_mut() {
                    let com_x = if mtot > 0.0 { mx / mtot } else { 0.0 };
                    let com_y = if mtot > 0.0 { my / mtot } else { 0.0 };
                    let angle_deg = com_x.atan2(-com_y).to_degrees();
                    writeln!(
                        w,
                        "{step},{t:.8e},{n_global:.0},{com_x:.8e},{com_y:.8e},{angle_deg:.6},{ke_trans:.8e},{ke_rot:.8e}"
                    )
                    .unwrap();
                }
            }
            "bpm_tension" => {
                let bonds = registry.expect::<BondStore>("record_step_and_perf");
                let mut b_half_loc = 0.0_f64;
                for i in 0..nlocal {
                    b_half_loc += bonds.bonds[i].len() as f64;
                }
                let n_bonds_active = 0.5 * comm.all_reduce_sum_f64(b_half_loc);
                let n_bonds_init = *state.n_bonds_init.get_or_insert(n_bonds_active);
                let n_bonds_broken = (n_bonds_init - n_bonds_active).max(0.0);
                let force_x_pull = comm.all_reduce_sum_f64(state.grip_force_x_local);
                let strain = if state.cfg.bpm_length0 > 0.0 {
                    (state.cfg.bpm_pull_vel * t) / state.cfg.bpm_length0
                } else {
                    0.0
                };
                if let Some(w) = state.trace_writer.as_mut() {
                    writeln!(
                        w,
                        "{step},{t:.8e},{n_global:.0},{n_bonds_active:.0},{n_bonds_broken:.0},{strain:.8e},{force_x_pull:.8e},{ke_trans:.8e}"
                    )
                    .unwrap();
                }
            }
            _ => {}
        }
    }

    if !is_end {
        return;
    }

    // ── Final barrier & throughput summary ──
    comm.barrier();
    let wall_s = state
        .t0
        .map(|t0| t0.elapsed().as_secs_f64())
        .unwrap_or(0.0);

    let nlocal = atoms.nlocal() as usize;
    let mut ke_loc = 0.0_f64;
    for i in 0..nlocal {
        let m = atoms.mass[i] as f64;
        let v = atoms.vel[i];
        ke_loc += 0.5 * m * ((v[0] as f64).powi(2) + (v[1] as f64).powi(2) + (v[2] as f64).powi(2));
    }
    let n_final = comm.all_reduce_sum_f64(nlocal as f64);
    let ke_final = comm.all_reduce_sum_f64(ke_loc);

    if comm.rank() != 0 {
        return;
    }
    if let Some(w) = state.trace_writer.as_mut() {
        w.flush().ok();
    }

    let decomp = comm.processor_decomposition();
    let ranks = comm.size();
    let atom_steps_per_s = if wall_s > 0.0 {
        (state.n_atoms_start * total_steps as f64) / wall_s
    } else {
        0.0
    };

    let out_dir = input.output_dir.clone().unwrap_or_else(|| ".".to_string());
    fs::create_dir_all(&out_dir).ok();
    let perf_path = format!("{out_dir}/perf.csv");
    let mut f = File::create(&perf_path)
        .unwrap_or_else(|e| panic!("cannot create {perf_path}: {e}"));
    writeln!(
        f,
        "ranks,px,py,pz,n_atoms,steps,wall_s,atom_steps_per_s,ke_final,n_atoms_final"
    )
    .unwrap();
    writeln!(
        f,
        "{ranks},{},{},{},{:.0},{total_steps},{wall_s:.6},{atom_steps_per_s:.2},{ke_final:.8e},{n_final:.0}",
        decomp[0], decomp[1], decomp[2], state.n_atoms_start
    )
    .unwrap();
}
