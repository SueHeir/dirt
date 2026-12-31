//! DEM contact analysis: coordination number, per-contact geometry output, and fabric tensor.
//!
//! Note: the per-contact CSV carries **geometry only** (tags, overlap, contact
//! point, contact normal) — no contact force. Force data lives in the
//! Hertz-Mindlin contact plugin's tangential-history store and is not coupled
//! here; see [`ContactRecord`].
//!
//! Provides [`ContactAnalysisPlugin`] which reads a `[contact_analysis]` TOML config section
//! and registers post-force systems for:
//! - **Per-atom coordination number** — count of active contacts per particle, exposed as
//!   thermo values (`coord_avg`, `coord_max`, `coord_min`) and as a per-atom dump scalar
//!   (`coordination`).
//! - **Rattler detection** — particles with fewer than 4 contacts are mechanically unstable
//!   in 3D (they lack the *d* + 1 = 4 constraints needed for static equilibrium). When
//!   enabled, the thermo output includes `n_rattlers` and `rattler_fraction`.
//! - **Per-contact CSV dump** — geometric data for every contact pair written to CSV files
//!   at configurable intervals. Each row contains atom tags, overlap, contact point, and
//!   contact normal. See [`ContactRecord`] for field details.
//! - **Fabric tensor** — the second-order fabric tensor *F_ij = (1/Nc) Σ n_i n_j* measures
//!   the directional distribution of contact normals. For a perfectly isotropic packing,
//!   *F ≈ (1/3) I*. Anisotropy (e.g. from shear) causes the diagonal components to deviate.
//!   The six independent components are output to thermo as `fabric_xx`, `fabric_yy`,
//!   `fabric_zz`, `fabric_xy`, `fabric_xz`, `fabric_yz`, along with the total `contacts`
//!   count.
//!
//! Contacts are counted by geometry. Overlaps between spheres of one clump are left out.
//! Overlaps between bonded particles count although they carry no contact force; they raise
//! the coordination number, hide rattlers and enter the fabric tensor and the files. Contacts
//! with walls do not count, so a particle that only a wall supports can appear as a rattler.
//!
//! # Configuration
//!
//! All fields are optional and have sensible defaults:
//!
//! ```toml
//! [contact_analysis]
//! interval = 1000        # dump per-contact CSV every N steps (0 = disabled, default: 0)
//! coordination = true    # compute per-atom coordination number (default: false)
//! rattlers = true        # detect rattler particles with < 4 contacts (default: false)
//! fabric_tensor = true   # compute fabric tensor to thermo output (default: false)
//! file_prefix = "contact" # prefix for contact CSV filenames (default: "contact")
//! ```
//!
//! # CSV Output Format
//!
//! When `interval > 0`, a CSV file is written every `interval` steps to
//! `<output_dir>/contact/<prefix>_<step>_rank<rank>.csv` with columns:
//!
//! | Column   | Type  | Description                                    |
//! |----------|-------|------------------------------------------------|
//! | `i_tag`  | u32   | Global tag of atom *i*                         |
//! | `j_tag`  | u32   | Global tag of atom *j*                         |
//! | `overlap`| f64   | Overlap / penetration depth (positive = contact)|
//! | `cx`     | f64   | Contact point x-coordinate                     |
//! | `cy`     | f64   | Contact point y-coordinate                     |
//! | `cz`     | f64   | Contact point z-coordinate                     |
//! | `nx`     | f64   | Contact normal x-component (unit, i → j)       |
//! | `ny`     | f64   | Contact normal y-component                     |
//! | `nz`     | f64   | Contact normal z-component                     |
//!
//! # Newton's-third-law accounting (half vs. full neighbor lists)
//!
//! Every metric here is computed in a single pass over the neighbor list, so
//! each result depends on whether that list uses **Newton's third law** — i.e.
//! whether a contacting pair *(i, j)* is visited **once** (`neighbor.newton ==
//! true`, half list) or **twice**, once as *(i, j)* and once as *(j, i)*
//! (`newton == false`, full list). The three accumulators each correct for this
//! differently so the reported quantities are list-independent:
//!
//! - **Coordination number.** When `newton`, the pair is seen once, so both
//!   endpoints are incremented in that single visit — `coordination[i] += 1` and
//!   `coordination[j] += 1`. A ghost *j* stands for a particle on another rank or
//!   across a periodic face; reverse communication adds its count to that particle.
//!   When `!newton`, the pair is seen twice, so only the *i* endpoint is
//!   incremented per visit; across the two visits each particle still ends up
//!   with the right count.
//! - **Fabric tensor.** Each contact's `n ⊗ n` outer product must contribute
//!   once. When `newton` the pair is visited once, so it is added at full weight
//!   (`vs = 1.0`); when `!newton` it is visited twice, so each visit adds half
//!   (`vs = 0.5`). The running contact count `nc` is incremented by the same
//!   weight, so the normalized tensor `F = (1/Nc) Σ n⊗n` is identical either
//!   way.
//! - **Per-contact CSV records.** Each physical contact must appear once. When
//!   `newton` the single visit is recorded; when `!newton` the duplicate is
//!   suppressed by recording only the visit in which *i* has the smaller tag.
//!
//! # Plugin ordering contract
//!
//! [`ContactAnalysisPlugin`] does not own a force or output pipeline — it hooks
//! into existing ones, so **registration order matters**:
//!
//! - A **Hertz-Mindlin contact plugin must be registered first.** A
//!   validation-only system in the `Force` phase requires the
//!   `"hertz_mindlin_contact"` label during schedule validation. With no system
//!   carrying that label, setup fails with a diagnostic naming
//!   `GranularDefaultPlugins` / `HertzMindlinContactPlugin`. The analysis itself
//!   runs in `PostForce`, after the whole `Force` phase has completed.
//! - **`PrintPlugin` must be registered first** when `coordination = true`. The
//!   plugin registers the `coordination` per-atom dump scalar against the
//!   `DumpRegistry` at build time; if the registry is absent setup fails with a
//!   diagnostic naming `CorePlugins` / `PrintPlugin`.
//!
//! In practice both are satisfied by adding `GranularDefaultPlugins` (contact)
//! and `CorePlugins` (which includes `PrintPlugin`) **before**
//! `ContactAnalysisPlugin`.

use std::{
    fs::{self, File},
    io::{BufWriter, Write},
};

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use serde::Deserialize;
use soil_derive::AtomData;

use dirt_atom::{same_body, DemAtom};
use dirt_schedule::{CONTACT_ANALYSIS, CONTACT_FORCE};
use soil_core::Neighbor;
use soil_core::{
    register_atom_data, Atom, CommResource, Config, Input, Optional, ParticleSimScheduleSet,
    ParticlesWith, Read, RunState, Write as ParticleWrite, REVERSE_SEND_FORCE,
};
use soil_print::{DumpRegistry, Thermo};

// ── Config ──────────────────────────────────────────────────────────────────

fn default_file_prefix() -> String {
    "contact".to_string()
}

/// Configuration for the `[contact_analysis]` TOML section.
///
/// All fields are optional; the defaults produce no output (everything disabled).
/// Enable individual analyses by setting the corresponding flag to `true`.
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct ContactAnalysisConfig {
    /// Dump per-contact CSV data every N steps.
    ///
    /// Set to 0 (the default) to disable CSV output entirely. When enabled,
    /// files are written to `<output_dir>/contact/<file_prefix>_<step>_rank<rank>.csv`.
    #[serde(default)]
    pub interval: usize,
    /// Compute per-atom coordination number (count of active contacts).
    ///
    /// Adds thermo values `coord_avg`, `coord_max`, `coord_min` and a per-atom
    /// dump scalar `coordination`.
    #[serde(default)]
    pub coordination: bool,
    /// Enable rattler detection (particles with fewer than 4 contacts in 3D).
    ///
    /// Requires `coordination = true` to be meaningful. Adds thermo values
    /// `n_rattlers` and `rattler_fraction`.
    #[serde(default)]
    pub rattlers: bool,
    /// Compute the fabric tensor and output its components to thermo.
    ///
    /// Adds thermo values `fabric_xx` .. `fabric_yz` (6 independent components)
    /// and `contacts` (total contact count).
    #[serde(default)]
    pub fabric_tensor: bool,
    /// File prefix for contact CSV output files (default: `"contact"`).
    #[serde(default = "default_file_prefix")]
    pub file_prefix: String,
}

impl Default for ContactAnalysisConfig {
    fn default() -> Self {
        Self {
            interval: 0,
            coordination: false,
            rattlers: false,
            fabric_tensor: false,
            file_prefix: default_file_prefix(),
        }
    }
}

/// Diagnostic for `[contact_analysis]` combinations that would otherwise do nothing.
///
/// Rattler counts are computed from the per-atom coordination data, so
/// `rattlers = true` requires `coordination = true`.  Without this guard the
/// plugin simply would not register the thermo system that reports
/// `n_rattlers`/`rattler_fraction`, making the requested output disappear
/// silently.
pub fn contact_analysis_config_warning(config: &ContactAnalysisConfig) -> Option<String> {
    if config.rattlers && !config.coordination {
        return Some(
            "WARNING: [contact_analysis] rattlers = true requires coordination = true; \
             n_rattlers and rattler_fraction will not be emitted."
                .to_string(),
        );
    }
    None
}

fn missing_dump_registry_diagnostic() -> String {
    "ContactAnalysisPlugin setup error: [contact_analysis] coordination = true registers the \
     per-atom dump scalar `coordination`, but DumpRegistry is missing. Add CorePlugins (or \
     soil_print::PrintPlugin) before ContactAnalysisPlugin."
        .to_string()
}

// ── Per-atom coordination data ──────────────────────────────────────────────

/// Per-atom contact analysis data stored via the `AtomData` system.
///
/// Currently holds the coordination number for each atom.  The `#[zero]`
/// attribute ensures values are reset to 0 at the start of each force
/// computation, and `#[reverse]` adds the counts of ghosts to their owners.
#[derive(AtomData)]
pub struct ContactAnalysis {
    /// Number of active contacts per atom.
    ///
    /// Stored as `f64` for compatibility with thermo averaging and the dump
    /// scalar interface (both expect `Vec<f64>`).
    #[reverse]
    #[zero]
    pub coordination: Vec<f64>,
}

impl ContactAnalysis {
    pub fn new() -> Self {
        ContactAnalysis {
            coordination: Vec::new(),
        }
    }
}

impl Default for ContactAnalysis {
    fn default() -> Self {
        Self::new()
    }
}

// ── Per-contact record ──────────────────────────────────────────────────────

/// A single contact record for contact network analysis.
///
/// Contains geometric data (overlap, contact point, contact normal) that can be
/// computed from the neighbor list. Force data requires coupling to the contact
/// force computation and is not included here.
#[derive(Clone, Debug)]
pub struct ContactRecord {
    /// Global tag of atom i.
    pub i_tag: u32,
    /// Global tag of atom j.
    pub j_tag: u32,
    /// Overlap (positive = penetration).
    pub overlap: f64,
    /// Contact point (x, y, z).
    pub cx: f64,
    pub cy: f64,
    pub cz: f64,
    /// Contact normal (unit vector from i to j).
    pub nx: f64,
    pub ny: f64,
    pub nz: f64,
}

/// Resource holding per-contact geometry data for the current timestep.
///
/// Records are cleared at the start of each contact-analysis pass and populated
/// only on dump steps (when `interval > 0` and `step % interval == 0`).
/// The [`dump_contact_records`] system writes them to CSV during
/// `PostFinalIntegration`.
pub struct ContactOutput {
    /// Contact records collected during the current step's neighbor traversal.
    pub records: Vec<ContactRecord>,
}

impl ContactOutput {
    pub fn new() -> Self {
        ContactOutput {
            records: Vec::with_capacity(1024),
        }
    }
}

impl Default for ContactOutput {
    fn default() -> Self {
        Self::new()
    }
}

/// Accumulator for the symmetric 3×3 fabric tensor *F_ij = (1/Nc) Σ n_i n_j*.
///
/// Filled during [`compute_contact_analysis`] (single neighbor traversal) and
/// read by [`push_fabric_tensor_to_thermo`].  The six independent components
/// of the symmetric tensor are stored as separate fields; `nc` is the running
/// contact count used to normalize the tensor after accumulation.
#[derive(Default)]
struct FabricTensorAccum {
    /// Σ nx·nx over all contacts.
    fxx: f64,
    /// Σ ny·ny over all contacts.
    fyy: f64,
    /// Σ nz·nz over all contacts.
    fzz: f64,
    /// Σ nx·ny over all contacts.
    fxy: f64,
    /// Σ nx·nz over all contacts.
    fxz: f64,
    /// Σ ny·nz over all contacts.
    fyz: f64,
    /// Total number of contacts (used as normalization denominator).
    nc: f64,
}

// ── Plugin ──────────────────────────────────────────────────────────────────

/// Contact analysis plugin providing coordination number, rattler detection,
/// per-contact CSV output, and fabric tensor computation.
///
/// Add this plugin to your `App` to enable any combination of contact analyses.
/// All features are controlled by the `[contact_analysis]` TOML config section
/// (see [`ContactAnalysisConfig`] for field details).
///
/// Systems are scheduled in `PostForce` (after `"hertz_mindlin_contact"`) so
/// that neighbor lists and particle positions are up to date.  CSV dumps run
/// in `PostFinalIntegration` alongside other output.
pub struct ContactAnalysisPlugin;

impl Plugin for ContactAnalysisPlugin {
    fn default_config(&self) -> Option<&str> {
        Some(
            r#"[contact_analysis]
# Dump per-contact data every N steps (0 = disabled)
interval = 0
# Compute per-atom coordination number
coordination = true
# Detect rattler particles (< 4 contacts in 3D)
rattlers = false
# Compute fabric tensor and output to thermo
fabric_tensor = false
# File prefix for contact CSV output
file_prefix = "contact""#,
        )
    }

    fn build(&self, app: &mut App) {
        let config = Config::load::<ContactAnalysisConfig>(app, "contact_analysis");
        if let Some(msg) = contact_analysis_config_warning(&config) {
            eprintln!("{}", msg);
        }

        // Always register ContactOutput for per-contact records
        app.add_resource(ContactOutput::new());
        app.add_resource(FabricTensorAccum::default());

        if config.coordination {
            if app
                .get_mut_resource(std::any::TypeId::of::<DumpRegistry>())
                .is_none()
            {
                panic!("{}", missing_dump_registry_diagnostic());
            }

            register_atom_data!(app, ContactAnalysis::new());

            // Register coordination as dump scalar.
            let dump_reg = app
                .get_mut_resource(std::any::TypeId::of::<DumpRegistry>())
                .unwrap_or_else(|| panic!("{}", missing_dump_registry_diagnostic()));
            dump_reg
                .borrow_mut()
                .downcast_mut::<DumpRegistry>()
                .expect("DumpRegistry should downcast — internal type mismatch")
                .register_scalar("coordination", |atoms, registry| {
                    let ca = registry.expect::<ContactAnalysis>("coordination dump");
                    let nlocal = atoms.nlocal() as usize;
                    ca.coordination[..nlocal].to_vec()
                });

            // Push coordination stats to thermo
            app.add_update_system(
                push_coordination_to_thermo
                    .after(CONTACT_ANALYSIS)
                    .after(REVERSE_SEND_FORCE),
                ParticleSimScheduleSet::PostForce,
            );
        }

        // Validate the contact dependency in the Force ScheduleSet where the
        // hertz_mindlin_contact label is registered.
        app.add_update_system(
            contact_analysis_requires_hertz_mindlin_contact_add_granular_default_plugins
                .requires(CONTACT_FORCE),
            ParticleSimScheduleSet::Force,
        );

        // Coordination + contact record collection + fabric tensor accumulation
        // (PostForce, after contact forces — single neighbor traversal)
        app.add_update_system(
            compute_contact_analysis
                .label(CONTACT_ANALYSIS)
                .before(REVERSE_SEND_FORCE),
            ParticleSimScheduleSet::PostForce,
        );

        // Contact CSV dump (PostFinalIntegration, with other output)
        if config.interval > 0 {
            app.add_update_system(
                dump_contact_records,
                ParticleSimScheduleSet::PostFinalIntegration,
            );
        }

        if config.fabric_tensor {
            // Fabric tensor thermo output reads the accumulator filled by compute_contact_analysis
            app.add_update_system(
                push_fabric_tensor_to_thermo.after(CONTACT_ANALYSIS),
                ParticleSimScheduleSet::PostForce,
            );
        }
    }

    fn try_build(&self, app: &mut App) -> Result<(), AppError> {
        let config = Config::try_load::<ContactAnalysisConfig>(app, "contact_analysis")
            .map_err(|error| AppError::message(error.to_string()))?;
        if config.coordination
            && app
                .get_mut_resource(std::any::TypeId::of::<DumpRegistry>())
                .is_none()
        {
            return Err(AppError::message(missing_dump_registry_diagnostic()));
        }
        self.build(app);
        Ok(())
    }
}

// ── Systems ─────────────────────────────────────────────────────────────────

fn contact_analysis_requires_hertz_mindlin_contact_add_granular_default_plugins() {}

/// Post-force system: iterate neighbor pairs once, detect contacts (overlap > 0),
/// increment coordination numbers, collect per-contact records, and accumulate
/// fabric tensor components — all in a single neighbor traversal.
#[allow(clippy::too_many_arguments)]
fn compute_contact_analysis(
    atoms: Res<Atom>,
    neighbor: Res<Neighbor>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Optional<ParticleWrite<ContactAnalysis>>)>,
    config: Res<ContactAnalysisConfig>,
    run_state: Res<RunState>,
    mut contact_output: ResMut<ContactOutput>,
    mut fabric: ResMut<FabricTensorAccum>,
) {
    particles.with(|(dem, mut analysis)| {
        let newton = neighbor.newton;
        let nlocal = atoms.nlocal() as usize;
        let has_coordination = config.coordination;
        let has_fabric = config.fabric_tensor;
        let collect_records = config.interval > 0 && run_state.total_cycle % config.interval == 0;

        // Clear previous step's records
        contact_output.records.clear();

        // Reset fabric tensor accumulator
        fabric.fxx = 0.0;
        fabric.fyy = 0.0;
        fabric.fzz = 0.0;
        fabric.fxy = 0.0;
        fabric.fxz = 0.0;
        fabric.fyz = 0.0;
        fabric.nc = 0.0;

        // Get mutable coordination data if enabled
        let mut ca = if has_coordination {
            analysis.take()
        } else {
            None
        };

        // Ensure coordination vec covers all atoms
        if let Some(ref mut ca) = ca {
            while ca.coordination.len() < atoms.len() {
                ca.coordination.push(0.0);
            }
        }

        for (i, j) in neighbor.pairs(nlocal) {
            if same_body(&dem, i, j) {
                continue;
            }
            let r1 = dem.radius[i];
            let r2 = dem.radius[j];

            let dx = atoms.pos[j][0] as f64 - atoms.pos[i][0] as f64;
            let dy = atoms.pos[j][1] as f64 - atoms.pos[i][1] as f64;
            let dz = atoms.pos[j][2] as f64 - atoms.pos[i][2] as f64;
            let dist_sq = dx * dx + dy * dy + dz * dz;
            let sum_r = r1 + r2;

            if dist_sq >= sum_r * sum_r {
                continue;
            }

            let distance = dist_sq.sqrt();
            if distance == 0.0 {
                continue;
            }

            let delta = sum_r - distance;
            if delta <= 0.0 {
                continue;
            }

            // This pair is in contact (overlap > 0)

            // Increment coordination for both atoms (newton on) or just i (newton off)
            if let Some(ref mut ca) = ca {
                ca.coordination[i] += 1.0;
                if newton {
                    ca.coordination[j] += 1.0;
                }
            }

            // Compute contact normal (needed for fabric tensor and contact records)
            let inv_dist = 1.0 / distance;
            let nx = dx * inv_dist;
            let ny = dy * inv_dist;
            let nz = dz * inv_dist;

            // Accumulate the symmetric fabric tensor: F_ij = (1/Nc) Σ n_i·n_j.
            // We sum the outer product n⊗n for each contact here and normalize
            // later in push_fabric_tensor_to_thermo by dividing by nc.
            if has_fabric {
                // When newton=false each pair visited twice, halve contribution
                let vs = if newton { 1.0 } else { 0.5 };
                fabric.fxx += nx * nx * vs;
                fabric.fyy += ny * ny * vs;
                fabric.fzz += nz * nz * vs;
                fabric.fxy += nx * ny * vs;
                fabric.fxz += nx * nz * vs;
                fabric.fyz += ny * nz * vs;
                fabric.nc += vs;
            }

            // Collect per-contact record if this is a dump step
            // When newton=false, each pair is visited twice, maybe on two ranks; tags pick one visit
            if collect_records && (newton || atoms.tag[i] < atoms.tag[j]) {
                // Contact point lies on the line segment between the two particle
                // centers, at the midpoint of the overlap region.  Starting from
                // the center of atom i, advance along the contact normal by
                // (r1 − δ/2), which places the point halfway into the overlap.
                let alpha = r1 - 0.5 * delta;
                let cx = atoms.pos[i][0] as f64 + alpha * nx;
                let cy = atoms.pos[i][1] as f64 + alpha * ny;
                let cz = atoms.pos[i][2] as f64 + alpha * nz;

                contact_output.records.push(ContactRecord {
                    i_tag: atoms.tag[i],
                    j_tag: atoms.tag[j],
                    overlap: delta,
                    cx,
                    cy,
                    cz,
                    nx,
                    ny,
                    nz,
                });
            }
        }
    });
}

/// Push coordination statistics (avg, max, min) and rattler counts to thermo output.
fn push_coordination_to_thermo(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Optional<Read<ContactAnalysis>>>,
    config: Res<ContactAnalysisConfig>,
    comm: Res<CommResource>,
    mut thermo: ResMut<Thermo>,
    run_state: Res<RunState>,
) {
    if thermo.interval == 0 || run_state.total_cycle % thermo.interval != 0 {
        return;
    }

    particles.with(|ca| {
        let Some(ca) = ca else {
            return;
        };
        let nlocal = atoms.nlocal() as usize;
        let mut sum = 0.0;
        let mut max_val: f64 = 0.0;
        let mut min_val: f64 = f64::MAX;
        let mut n_rattlers: usize = 0;

        for i in 0..nlocal {
            let c = ca.coordination[i];
            sum += c;
            if c > max_val {
                max_val = c;
            }
            if c < min_val {
                min_val = c;
            }
            // Rattler: particle with < 4 contacts (in 3D, needs d+1 = 4 for stability)
            if c < 4.0 {
                n_rattlers += 1;
            }
        }

        let global_sum = comm.all_reduce_sum_f64(sum);
        // MPI has all_reduce_min but not all_reduce_max, so compute global max
        // as max(x) = −min(−x).
        let global_max = -comm.all_reduce_min_f64(-max_val);
        // An empty rank contributes f64::MAX, which is left only if every rank is empty.
        let global_min = comm.all_reduce_min_f64(min_val);
        let global_min = if global_min < f64::MAX {
            global_min
        } else {
            0.0
        };
        let global_atoms = comm.all_reduce_sum_f64(nlocal as f64);
        let avg = if global_atoms > 0.0 {
            global_sum / global_atoms
        } else {
            0.0
        };

        thermo.set("coord_avg", avg);
        thermo.set("coord_max", global_max);
        thermo.set("coord_min", global_min);

        if config.rattlers {
            let global_rattlers = comm.all_reduce_sum_f64(n_rattlers as f64);
            thermo.set("n_rattlers", global_rattlers);
            thermo.set(
                "rattler_fraction",
                if global_atoms > 0.0 {
                    global_rattlers / global_atoms
                } else {
                    0.0
                },
            );
        }
    });
}

/// Normalize and push fabric tensor components from the accumulator to thermo.
///
/// The fabric tensor *F_ij = (1/Nc) Σ n_i n_j* is a symmetric 3×3 tensor that
/// characterizes the directional distribution of contact normals.  Its trace
/// is always 1 (since each *n* is a unit vector).  For an isotropic packing
/// the diagonal entries are ≈ 1/3 and off-diagonal entries are ≈ 0.
///
/// The accumulator is filled by [`compute_contact_analysis`]; this system only
/// performs the MPI reduction and normalization by the global contact count.
fn push_fabric_tensor_to_thermo(
    fabric: Res<FabricTensorAccum>,
    comm: Res<CommResource>,
    mut thermo: ResMut<Thermo>,
    run_state: Res<RunState>,
) {
    if thermo.interval == 0 || run_state.total_cycle % thermo.interval != 0 {
        return;
    }

    // MPI reduce
    let global_fxx = comm.all_reduce_sum_f64(fabric.fxx);
    let global_fyy = comm.all_reduce_sum_f64(fabric.fyy);
    let global_fzz = comm.all_reduce_sum_f64(fabric.fzz);
    let global_fxy = comm.all_reduce_sum_f64(fabric.fxy);
    let global_fxz = comm.all_reduce_sum_f64(fabric.fxz);
    let global_fyz = comm.all_reduce_sum_f64(fabric.fyz);
    let global_nc = comm.all_reduce_sum_f64(fabric.nc);

    if global_nc > 0.0 {
        let inv_nc = 1.0 / global_nc;
        thermo.set("fabric_xx", global_fxx * inv_nc);
        thermo.set("fabric_yy", global_fyy * inv_nc);
        thermo.set("fabric_zz", global_fzz * inv_nc);
        thermo.set("fabric_xy", global_fxy * inv_nc);
        thermo.set("fabric_xz", global_fxz * inv_nc);
        thermo.set("fabric_yz", global_fyz * inv_nc);
    } else {
        thermo.set("fabric_xx", 0.0);
        thermo.set("fabric_yy", 0.0);
        thermo.set("fabric_zz", 0.0);
        thermo.set("fabric_xy", 0.0);
        thermo.set("fabric_xz", 0.0);
        thermo.set("fabric_yz", 0.0);
    }

    thermo.set("contacts", global_nc);
}

/// Dump per-contact records to CSV file.
fn dump_contact_records(
    contact_output: Res<ContactOutput>,
    config: Res<ContactAnalysisConfig>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
    input: Res<Input>,
) {
    if config.interval == 0 {
        return;
    }
    let step = run_state.total_cycle;
    if step % config.interval != 0 {
        return;
    }

    let rank = comm.rank();
    let base_dir = match input.output_dir.as_deref() {
        Some(dir) => format!("{}/contact", dir),
        None => "contact".to_string(),
    };

    if let Err(e) = dump_contact_csv(
        &contact_output.records,
        &base_dir,
        &config.file_prefix,
        step,
        rank,
    ) {
        eprintln!("WARNING: Contact dump failed at step {}: {}", step, e);
    }
}

/// Write contact records to a CSV file at `<base_dir>/<prefix>_<step>_rank<rank>.csv`.
///
/// Creates `base_dir` if it does not exist.  Returns an `io::Result` so the
/// caller can handle errors (e.g. log a warning) without panicking.
fn dump_contact_csv(
    records: &[ContactRecord],
    base_dir: &str,
    prefix: &str,
    step: usize,
    rank: i32,
) -> std::io::Result<()> {
    fs::create_dir_all(base_dir)?;
    let filename = format!("{}/{}_{:06}_rank{}.csv", base_dir, prefix, step, rank);
    let file = File::create(&filename)?;
    let mut w = BufWriter::new(file);

    writeln!(w, "i_tag,j_tag,overlap,cx,cy,cz,nx,ny,nz")?;

    for r in records {
        writeln!(
            w,
            "{},{},{},{},{},{},{},{},{}",
            r.i_tag, r.j_tag, r.overlap, r.cx, r.cy, r.cz, r.nx, r.ny, r.nz
        )?;
    }

    Ok(())
}

// ── Tests ───────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use grass_app::App;
    use soil_core::Neighbor;
    use soil_core::{Atom, AtomDataRegistry};
    use std::panic::{catch_unwind, AssertUnwindSafe};

    fn panic_message(panic: Box<dyn std::any::Any + Send>) -> String {
        if let Some(msg) = panic.downcast_ref::<String>() {
            msg.clone()
        } else if let Some(msg) = panic.downcast_ref::<&str>() {
            msg.to_string()
        } else {
            "<non-string panic>".to_string()
        }
    }

    /// Helper: create a neighbor list from atom positions using brute force.
    fn build_neighbor_list(atoms: &Atom) -> Neighbor {
        let nlocal = atoms.nlocal() as usize;
        let ntotal = atoms.len();
        let mut neighbor = Neighbor::new();

        // Build CSR neighbor list manually
        neighbor.neighbor_offsets = vec![0u32; nlocal + 1];
        neighbor.neighbor_indices.clear();

        for i in 0..nlocal {
            neighbor.neighbor_offsets[i] = neighbor.neighbor_indices.len() as u32;
            for j in (i + 1)..ntotal {
                let dx = atoms.pos[j][0] as f64 - atoms.pos[i][0] as f64;
                let dy = atoms.pos[j][1] as f64 - atoms.pos[i][1] as f64;
                let dz = atoms.pos[j][2] as f64 - atoms.pos[i][2] as f64;
                let dist_sq = dx * dx + dy * dy + dz * dz;
                // Use cutoff_radius sum as neighbor cutoff
                let cut = atoms.cutoff_radius[i] as f64 + atoms.cutoff_radius[j] as f64;
                if dist_sq < cut * cut * 1.5 {
                    // generous skin
                    neighbor.neighbor_indices.push(j as u32);
                }
            }
        }
        neighbor.neighbor_offsets[nlocal] = neighbor.neighbor_indices.len() as u32;
        neighbor
    }

    fn make_dem_atom(n: usize) -> DemAtom {
        let mut dem = DemAtom::new();
        for _ in 0..n {
            dem.radius.push(0.5);
            dem.density.push(2500.0);
            dem.inv_inertia.push(1.0);
            dem.quaternion.push([1.0, 0.0, 0.0, 0.0]);
            dem.omega.push([0.0; 3]);
            dem.ang_mom.push([0.0; 3]);
            dem.torque.push([0.0; 3]);
            dem.body_id.push(0.0);
        }
        dem
    }

    /// Run the coordination counting loop (same logic as compute_contact_analysis).
    fn count_coordination(
        atoms: &Atom,
        neighbor: &Neighbor,
        dem: &DemAtom,
        coordination: &mut [f64],
    ) {
        let nlocal = atoms.nlocal() as usize;
        for (i, j) in neighbor.pairs(nlocal) {
            let r1 = dem.radius[i];
            let r2 = dem.radius[j];
            let dx = atoms.pos[j][0] as f64 - atoms.pos[i][0] as f64;
            let dy = atoms.pos[j][1] as f64 - atoms.pos[i][1] as f64;
            let dz = atoms.pos[j][2] as f64 - atoms.pos[i][2] as f64;
            let dist_sq = dx * dx + dy * dy + dz * dz;
            let sum_r = r1 + r2;
            if dist_sq >= sum_r * sum_r {
                continue;
            }
            let distance = dist_sq.sqrt();
            if distance == 0.0 {
                continue;
            }
            let delta = sum_r - distance;
            if delta <= 0.0 {
                continue;
            }
            coordination[i] += 1.0;
            if j < nlocal {
                coordination[j] += 1.0;
            }
        }
    }

    #[test]
    fn test_two_touching_particles_coordination() {
        // Two particles at distance 0.9, each radius 0.5 → overlap = 0.1
        let mut atoms = Atom::new();
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, 0.0], 0.5, 1.0);
            atoms.push_test_atom(2, [0.9, 0.0, 0.0], 0.5, 1.0);
        }
        // SAFETY: core-only test fixture with 2 pushed atoms and no registered extensions.
        unsafe { atoms.set_layout_unchecked(2, 0, 2) };

        let dem = make_dem_atom(2);
        let neighbor = build_neighbor_list(&atoms);
        let mut coordination = vec![0.0; 2];

        count_coordination(&atoms, &neighbor, &dem, &mut coordination);

        assert_eq!(coordination[0], 1.0, "atom 0 should have coord=1");
        assert_eq!(coordination[1], 1.0, "atom 1 should have coord=1");
    }

    #[test]
    fn test_isolated_particle_coordination() {
        // Two particles far apart: no contact
        let mut atoms = Atom::new();
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, 0.0], 0.5, 1.0);
            atoms.push_test_atom(2, [5.0, 0.0, 0.0], 0.5, 1.0);
        }
        // SAFETY: core-only test fixture with 2 pushed atoms and no registered extensions.
        unsafe { atoms.set_layout_unchecked(2, 0, 2) };

        let dem = make_dem_atom(2);
        let neighbor = build_neighbor_list(&atoms);
        let mut coordination = vec![0.0; 2];

        count_coordination(&atoms, &neighbor, &dem, &mut coordination);

        assert_eq!(coordination[0], 0.0, "atom 0 should have coord=0");
        assert_eq!(coordination[1], 0.0, "atom 1 should have coord=0");
    }

    #[test]
    fn test_four_particle_chain_coordination() {
        // Four particles in a chain along x-axis, each touching its neighbor:
        // 0 @ x=0, 1 @ x=0.9, 2 @ x=1.8, 3 @ x=2.7
        // All radius=0.5, so overlap between adjacent = 0.1
        // Expected: [0]=1, [1]=2, [2]=2, [3]=1
        let mut atoms = Atom::new();
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, 0.0], 0.5, 1.0);
            atoms.push_test_atom(2, [0.9, 0.0, 0.0], 0.5, 1.0);
            atoms.push_test_atom(3, [1.8, 0.0, 0.0], 0.5, 1.0);
            atoms.push_test_atom(4, [2.7, 0.0, 0.0], 0.5, 1.0);
        }
        // SAFETY: core-only test fixture with 4 pushed atoms and no registered extensions.
        unsafe { atoms.set_layout_unchecked(4, 0, 4) };

        let dem = make_dem_atom(4);
        let neighbor = build_neighbor_list(&atoms);
        let mut coordination = vec![0.0; 4];

        count_coordination(&atoms, &neighbor, &dem, &mut coordination);

        assert_eq!(coordination[0], 1.0, "end atom 0: coord=1");
        assert_eq!(coordination[1], 2.0, "middle atom 1: coord=2");
        assert_eq!(coordination[2], 2.0, "middle atom 2: coord=2");
        assert_eq!(coordination[3], 1.0, "end atom 3: coord=1");
    }

    #[test]
    fn test_rattler_detection() {
        // 5 particles: center particle touching all 4 others → coord=4
        // Outer particles only touch center → coord=1 (rattlers)
        let mut atoms = Atom::new();
        unsafe {
            atoms.push_test_atom(1, [0.0, 0.0, 0.0], 0.5, 1.0); // center
            atoms.push_test_atom(2, [0.9, 0.0, 0.0], 0.5, 1.0); // rattler
            atoms.push_test_atom(3, [-0.9, 0.0, 0.0], 0.5, 1.0); // rattler
            atoms.push_test_atom(4, [0.0, 0.9, 0.0], 0.5, 1.0); // rattler
            atoms.push_test_atom(5, [0.0, -0.9, 0.0], 0.5, 1.0); // rattler
        }
        // SAFETY: core-only test fixture with 5 pushed atoms and no registered extensions.
        unsafe { atoms.set_layout_unchecked(5, 0, 5) };

        let dem = make_dem_atom(5);
        let neighbor = build_neighbor_list(&atoms);
        let mut coordination = vec![0.0; 5];

        count_coordination(&atoms, &neighbor, &dem, &mut coordination);

        // Center has 4 contacts, all others have 1
        assert_eq!(coordination[0], 4.0, "center should have coord=4");
        assert_eq!(coordination[1], 1.0, "outer should have coord=1");

        // Rattler count: particles with < 4 contacts
        let n_rattlers = coordination.iter().filter(|&&c| c < 4.0).count();
        assert_eq!(n_rattlers, 4, "4 outer particles are rattlers");
    }

    #[test]
    fn test_contact_record_csv_output() {
        let records = vec![ContactRecord {
            i_tag: 1,
            j_tag: 2,
            overlap: 0.1,
            cx: 0.45,
            cy: 0.0,
            cz: 0.0,
            nx: 1.0,
            ny: 0.0,
            nz: 0.0,
        }];

        let dir = std::env::temp_dir().join("dem_contact_test");
        let _ = fs::remove_dir_all(&dir);
        let result = dump_contact_csv(&records, dir.to_str().unwrap(), "contact", 1000, 0);
        assert!(result.is_ok(), "CSV dump should succeed");

        let content = fs::read_to_string(dir.join("contact_001000_rank0.csv")).unwrap();
        assert!(content.starts_with("i_tag,j_tag,overlap,"));
        assert!(content.contains("1,2,0.1,0.45,0,0,1,0,0"));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_fabric_tensor_isotropic() {
        // 6 contacts with normals along ±x, ±y, ±z → isotropic
        // F_xx = F_yy = F_zz = 2/6 = 1/3, off-diag = 0
        let normals: Vec<[f64; 3]> = vec![
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ];

        let nc = normals.len() as f64;
        let mut fxx = 0.0;
        let mut fyy = 0.0;
        let mut fzz = 0.0;
        let mut fxy = 0.0;
        let mut fxz = 0.0;
        let mut fyz = 0.0;

        for n in &normals {
            fxx += n[0] * n[0];
            fyy += n[1] * n[1];
            fzz += n[2] * n[2];
            fxy += n[0] * n[1];
            fxz += n[0] * n[2];
            fyz += n[1] * n[2];
        }

        let inv_nc = 1.0 / nc;
        assert!(
            (fxx * inv_nc - 1.0 / 3.0).abs() < 1e-10,
            "F_xx should be 1/3"
        );
        assert!(
            (fyy * inv_nc - 1.0 / 3.0).abs() < 1e-10,
            "F_yy should be 1/3"
        );
        assert!(
            (fzz * inv_nc - 1.0 / 3.0).abs() < 1e-10,
            "F_zz should be 1/3"
        );
        assert!((fxy * inv_nc).abs() < 1e-10, "F_xy should be 0");
        assert!((fxz * inv_nc).abs() < 1e-10, "F_xz should be 0");
        assert!((fyz * inv_nc).abs() < 1e-10, "F_yz should be 0");
    }

    #[test]
    fn test_contact_analysis_config_defaults() {
        let config = ContactAnalysisConfig::default();
        assert_eq!(config.interval, 0);
        assert!(!config.coordination);
        assert!(!config.rattlers);
        assert!(!config.fabric_tensor);
        assert_eq!(config.file_prefix, "contact");
    }

    #[test]
    fn test_rattlers_without_coordination_warns() {
        let config = ContactAnalysisConfig {
            rattlers: true,
            coordination: false,
            ..ContactAnalysisConfig::default()
        };

        let msg = contact_analysis_config_warning(&config)
            .expect("rattlers without coordination must produce a diagnostic");
        assert!(
            msg.contains("rattlers = true"),
            "must name the enabled setting: {msg}"
        );
        assert!(
            msg.contains("coordination = true"),
            "must name the required setting: {msg}"
        );
        assert!(
            msg.contains("n_rattlers") && msg.contains("rattler_fraction"),
            "must name the missing outputs: {msg}"
        );
    }

    #[test]
    fn test_rattlers_with_coordination_is_clean() {
        let config = ContactAnalysisConfig {
            rattlers: true,
            coordination: true,
            ..ContactAnalysisConfig::default()
        };

        assert!(
            contact_analysis_config_warning(&config).is_none(),
            "rattlers with coordination enabled is valid and must not warn"
        );
    }

    #[test]
    fn coordination_without_print_plugin_reports_setup_diagnostic() {
        let mut app = App::new();
        app.add_resource(Config::from_str(
            r#"
[contact_analysis]
coordination = true
"#,
        ));

        let err = catch_unwind(AssertUnwindSafe(|| {
            app.add_plugins(ContactAnalysisPlugin);
        }))
        .expect_err("missing DumpRegistry should fail during plugin setup");
        let msg = panic_message(err);

        assert!(
            msg.contains("ContactAnalysisPlugin setup error"),
            "diagnostic should name setup failure: {msg}"
        );
        assert!(
            msg.contains("DumpRegistry"),
            "diagnostic should name missing resource: {msg}"
        );
        assert!(
            msg.contains("CorePlugins") && msg.contains("PrintPlugin"),
            "diagnostic should name the plugins that fix the setup: {msg}"
        );
        assert!(
            !msg.contains("DumpRegistry not found"),
            "old raw expect panic should not surface: {msg}"
        );
    }

    #[test]
    fn missing_contact_label_reports_setup_diagnostic() {
        let mut app = App::new();
        app.add_plugins(ContactAnalysisPlugin);

        let err = catch_unwind(AssertUnwindSafe(|| {
            app.organize_systems();
        }))
        .expect_err("missing hertz_mindlin_contact label should fail schedule validation");
        let msg = panic_message(err);

        assert!(
            msg.contains("requires label \"hertz_mindlin_contact\""),
            "diagnostic should name the missing contact label: {msg}"
        );
        assert!(
            msg.contains("granular_default_plugins"),
            "diagnostic should point toward GranularDefaultPlugins in the setup checker name: {msg}"
        );
    }

    fn labeled_contact_force_for_ordering_test() {}

    #[test]
    fn contact_label_in_force_phase_allows_schedule_to_organize() {
        let mut app = App::new();
        let atoms = Atom::default();
        let mut registry = AtomDataRegistry::default();
        registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
        app.add_resource(atoms);
        app.add_resource(Neighbor::default());
        app.add_resource(registry);
        app.add_resource(RunState::new());
        app.add_update_system(
            labeled_contact_force_for_ordering_test.label(CONTACT_FORCE),
            ParticleSimScheduleSet::Force,
        );
        app.add_plugins(ContactAnalysisPlugin);

        app.organize_systems();
    }
}
