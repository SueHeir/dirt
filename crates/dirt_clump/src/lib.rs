//! Multisphere/clump rigid body composites for non-spherical DEM particles.
//!
//! A **clump** is a rigid body composed of multiple overlapping spheres. Each sphere
//! participates in normal contact detection, but forces are aggregated to its
//! [`MultisphereBody`]. The body integrates translational + rotational (Euler equation)
//! dynamics, then sub-sphere positions/velocities are derived from body state.
//!
//! # Architecture
//!
//! - **No phantom parent atom.** Body data lives in [`MultisphereBodyStore`], not in
//!   the atom arrays. Each sub-sphere atom references its body via `body_id` in
//!   [`ClumpAtom`].
//! - **Full inertia tensor.** Analytically via parallel axis theorem, or Monte Carlo
//!   for overlapping spheres. Diagonalized to principal moments + axes quaternion.
//! - **Euler equation integration.** Torque → principal frame, Euler α, half-kick ω.
//!
//! # Contact-exclusion contract
//!
//! Sub-spheres of the *same* body must never push on each other — they are held
//! rigid, so an intra-body "contact" would be a spurious internal force. This
//! crate does **not** silently filter the neighbor list; instead every
//! contact-force consumer is responsible for skipping same-body pairs.
//!
//! The single exclusion predicate is [`dirt_atom::same_body`], which reads
//! `DemAtom::body_id`. [`insert_clump`] writes each sub-sphere's clump id into
//! **both** [`ClumpAtom::body_id`] (used by this crate's own integration
//! systems) and `DemAtom::body_id` (the exclusion mirror), precisely so that
//! force plugins can test the predicate without depending on `dirt_clump` —
//! `dirt_granular` does not, and must not have to.
//!
//! ```ignore
//! // inside a pair loop over (i, j) from the neighbor list:
//! if dirt_atom::same_body(&dem, i, j) {
//!     continue; // sub-spheres of one rigid body do not interact
//! }
//! ```
//!
//! It returns `true` only when both atoms carry a non-zero `body_id` and those
//! ids match. The granular contact kernels in `dirt_granular` already honor this
//! contract; any custom force plugin that iterates the neighbor list must do the
//! same, or rigid bodies will self-repel and fly apart.
//!
//! # Rigid-body integration
//!
//! Each body is advanced with a velocity-Verlet scheme that follows LIGGGHTS's
//! `FixMultisphere` (helper names are mirrored: [`body::angmom_to_omega`],
//! `richardson`, `vecquat`). Two design choices are worth calling out:
//!
//! - **Angular momentum is the integrated state.** The body stores `angmom`
//!   (space-frame angular momentum) and treats it as the primary rotational
//!   variable, half-kicked by the torque each step (`L += ½ dt τ`). Angular
//!   velocity `omega` is *derived* from `angmom` on demand via
//!   [`body::angmom_to_omega`], never integrated directly. This keeps the update
//!   stable for the asymmetric inertia tensors of non-spherical clumps, where
//!   integrating `omega` through Euler's equation directly is fragile.
//! - **Richardson-extrapolated quaternion update.** The orientation quaternion
//!   is advanced by a private `richardson` routine: it takes one full step and
//!   two half-steps (recomputing `omega` at the half-step orientation) and
//!   extrapolates `q ← 2 q_half − q_full` for second-order accuracy, then
//!   renormalizes.
//!
//! ## Two quaternions
//!
//! A body carries **two** orientation quaternions, and the distinction matters:
//!
//! - `quaternion` — **body → space**: the live orientation of the body frame in
//!   the world, updated every step by the Richardson integrator.
//! - `principal_axes` — **body → principal**: a *fixed* rotation (set at
//!   creation) from the body frame to the frame in which the inertia tensor is
//!   diagonal (`principal_moments`).
//!
//! Inertia work is only simple in the principal frame, so wherever a
//! principal-frame mapping is needed the two are composed:
//! `q_principal→space = quaternion * principal_axes` (Hamilton product). That
//! composed quaternion is what [`body::angmom_to_omega`] expects — it rotates
//! `angmom` into the principal frame, divides by `principal_moments`, and
//! rotates the resulting `omega` back to space.
//!
//! # Inertia computation
//!
//! At body creation the inertia tensor is built one of two ways, auto-selected
//! by [`body::has_overlap`]:
//!
//! - **Non-overlapping spheres** → [`compute_inertia_tensor_analytical`]
//!   (exact, parallel-axis theorem).
//! - **Overlapping spheres** → [`compute_inertia_tensor_montecarlo`] with a
//!   **hardcoded 100 000 samples**. Monte Carlo integration over the bounding
//!   box double-counts overlap volume correctly. The default sampler derives a
//!   deterministic seed from the clump definition, density, and sample count, so
//!   repeated runs of the same clump definition get the same estimate; callers
//!   that need their own bounded stream can use
//!   [`compute_inertia_tensor_montecarlo_seeded`]. Sampling error remains the
//!   usual Monte Carlo error (roughly a few percent at this sample count). Both
//!   paths are then diagonalized into `principal_moments` + `principal_axes`.
//!
//! Each sub-sphere atom carries a share of the body mass proportional to its own
//! volume, so per-atom mass, and with it the total weight, sums to the body's.
//!
//! The scalar helper [`compute_clump_inertia`] is **legacy** — it returns only a
//! single averaged moment (the trace / 3) and is kept for backward
//! compatibility. New code should use the full-tensor functions above.
//!
//! # Forces from fixes
//!
//! Forces are collected from the sub-spheres in `PreFinalIntegration`, so a system that
//! changes `Atom::force` of a sub-sphere acts on the clump if it runs in `PostForce` or earlier.
//!
//! # Leaving the box
//!
//! Like a sphere, a clump leaves through a non-periodic face when its centre does. The body and
//! all its sub-spheres are then removed together, at the next rebuild of the neighbor list.
//! Sub-spheres may lie outside the box while the centre of mass is inside.
//!
//! # Restart
//!
//! A checkpoint holds the full state of every body, so a resumed run continues the
//! uninterrupted one. The checkpoint decides which clumps exist: `[[clump.insert]]` is
//! ignored when one is loaded. Checkpoints of clumps from versions that did not save the
//! bodies are refused.
//!
//! Add `ClumpPlugin` after the plugin that loads the checkpoint (`PrintPlugin`, part of
//! `CorePlugins`); a restart in the other order is an error.
//!
//! # Gravity
//!
//! Gravity acts on a clump as its total weight at the centre of mass, with no torque,
//! for any sphere sizes and overlap. Each sub-sphere's force still includes its share
//! of the weight, so per-atom fixes apply to it: freezing every sub-sphere holds the
//! clump, and freezing some removes only their shares. The rest still acts at the
//! centre of mass. [`dirt_atom::CentralForce`] records those shares.
//!
//! # Contact damping
//!
//! Contact damping uses the mass of the whole body for every sphere of a clump, against other
//! particles and all walls, whether or not the spheres overlap. An impact through the centre of
//! mass on one sphere therefore has the restitution of a single sphere with the mass and contact
//! radius of that body. Two kinds of impact lose more energy than that:
//!
//! - **Off centre.** The clump also turns, so the mass that resists the contact is smaller than
//!   the body mass.
//! - **On several spheres at once.** Each contact is damped with the whole mass. Two equal spheres
//!   that land together are damped √2 times too strongly.
//!
//! With Hertz contact, `restitution = 0.6` and a wall, a dimer of separate spheres rebounds at
//! 0.717 on one sphere, as a single sphere does, at 0.676 when tilted by 45° (at the contact), and
//! at 0.633 when it lands flat. LAMMPS gives the same values: `pair_style granular` and
//! `fix wall/gran` also replace the mass of a particle in a rigid body by the mass of the body
//! ([`pair_granular.cpp`](https://github.com/lammps/lammps/blob/stable_22Jul2025/src/GRANULAR/pair_granular.cpp),
//! [fix wall/gran](https://docs.lammps.org/fix_wall_gran.html)).
//!
//! Type-C rolling damping (`rolling_model = "type_c"`, between particles only) takes its rolling
//! inertia `7/5 M r²` from the body mass `M` and the sphere radius `r`. `rolling_damping` therefore
//! acts between two clumps, which earlier versions left undamped, and a contact with a single
//! sphere counts the inertia of both. This is not the clump's real inertia about the contact, so
//! the damping ratio is approximate. For a compact clump of seven spheres it is about 2.1 times
//! smaller than `rolling_damping`. LAMMPS has no Type-C model to compare with.
//!
//! [`BodyMass`] holds the body mass of each atom; `Atom::mass` remains the share of each sphere.
//!
//! # Configuration
//!
//! Clump definitions and insertion live under the `[clump]` TOML section
//! (separate from `[dem]` which uses `deny_unknown_fields`).
//!
//! ```toml
//! [[clump.definitions]]
//! name = "dimer"
//! spheres = [
//!     { offset = [-0.0003, 0.0, 0.0], radius = 0.001 },
//!     { offset = [0.0003, 0.0, 0.0], radius = 0.001 },
//! ]
//!
//! [[clump.insert]]
//! definition = "dimer"
//! count = 100
//! density = 2500.0
//! material = "glass"
//! velocity = 0.5
//! region = { type = "block", min = [0.001, 0.001, 0.001], max = [0.019, 0.019, 0.019] }
//! ```

// Public API documentation-completeness gate: every public item in this crate
// must carry a doc comment. Enforced on both `cargo build` (rustc) and
// `cargo doc` (rustdoc; e.g. `RUSTDOCFLAGS="-D missing_docs"`). Document real
// API intent here — do not add empty doc comments just to satisfy the lint.
#![deny(missing_docs)]

use std::collections::HashSet;
use std::f64::consts::PI;

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use rand::{rngs::StdRng, Rng, SeedableRng};
use serde::Deserialize;

use soil_core::{
    register_atom_data, Accum, Atom, AtomDataRegistry, CommResource, CommState, Config, Domain,
    Group, GroupRegistry, Optional, ParticleSimScheduleSet, ParticleStore, ParticleStoreError,
    ParticlesWith, Read, Real, Region, RunConfig, RunState, ScheduleSetupSet, Write,
    DECIDE_REBUILD, EXCHANGE, PBC, UPDATE_CYCLE,
};
use soil_deform::DeformState;
use soil_fixes::PinRegistry;
use soil_print::{check_stage_end_save, write_restart, RestartConfig};

#[cfg(feature = "mpi_backend")]
use soil_core::CommTopology;

use dirt_atom::{
    is_long_placement, kept_of, nearest_in_cell, BodyMass, CentralForce, DemAtom, PeriodicBox,
    SpatialHash, StartReport,
};
use dirt_fixes::FixesRegistry;
use dirt_schedule::{
    CLUMP_EXCHANGE, CLUMP_FINAL_INTEGRATION, CLUMP_FORCE_AGGREGATION, CLUMP_GHOST_CUTOFF,
    CLUMP_INITIAL_INTEGRATION, CLUMP_INSERT, CLUMP_PBC, CLUMP_POSITION_UPDATE,
    CLUMP_PRE_EXCHANGE_UPDATE, CLUMP_REMAP, CLUMP_RESTORE, CLUMP_SNAP,
};

mod atom;
pub mod body;
pub use atom::ClumpAtom;
pub use body::{
    compute_inertia_tensor_analytical, compute_inertia_tensor_montecarlo,
    compute_inertia_tensor_montecarlo_seeded, diagonalize_inertia, has_overlap,
    jacobi_eigendecomposition, rotation_matrix_to_quaternion, MultisphereBody,
    MultisphereBodyStore,
};

// ── Configuration ────────────────────────────────────────────────────────────

/// A single sphere within a clump definition.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct ClumpSphereConfig {
    /// Offset from clump center of mass in body frame [x, y, z].
    pub offset: [f64; 3],
    /// Sphere radius.
    pub radius: f64,
}

/// A clump type definition from `[[clump.definitions]]`.
#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
pub struct ClumpDef {
    /// Name of this clump type, referenced by insertion config.
    pub name: String,
    /// Spheres composing this clump (positions relative to COM).
    pub spheres: Vec<ClumpSphereConfig>,
}

/// A clump insertion block from `[[clump.insert]]`.
#[derive(Deserialize, Clone, Debug)]
pub struct ClumpInsertConfig {
    /// Name of the clump definition to insert.
    pub definition: String,
    /// Number of clumps to insert.
    pub count: u32,
    /// Particle density (kg/m³).
    pub density: f64,
    /// Material name (must match a `[[dem.materials]]` entry).
    pub material: String,
    /// Random velocity magnitude (m/s). Each component is uniform in [-v, +v]; 0 inserts at rest.
    #[serde(default)]
    pub velocity: Option<f64>,
    /// Insertion region. Defaults to domain bounds inset by effective clump radius.
    #[serde(default)]
    pub region: Option<Region>,
    /// When `true`, each inserted clump is given an independent, uniformly random
    /// 3-D orientation (its definition offsets are rotated by a random unit
    /// quaternion). Default `false` — all clumps share the definition orientation.
    /// Randomising is essential for shape-anisotropic bodies (e.g. hooking
    /// "monkeys"): identically-oriented anisotropic clumps interlock coherently
    /// and jam/overlap on compaction, whereas random orientations pack naturally.
    #[serde(default)]
    pub random_orientation: bool,
    /// Seed for deterministic clump insertion. Defaults to 0.
    ///
    /// The seed drives candidate positions, optional random orientations, and
    /// random velocities so repeated runs with the same config produce the same
    /// inserted clump state.
    #[serde(default)]
    pub seed: Option<u64>,
}

/// TOML `[clump]` — top-level clump configuration.
///
/// Separate from `[dem]` because `DemConfig` uses `deny_unknown_fields`.
#[derive(Deserialize, Clone, Default)]
pub struct ClumpTopConfig {
    /// Clump shape definitions (`[[clump.definitions]]`), each a named
    /// multisphere template referenced by insertion commands.
    #[serde(default)]
    pub definitions: Option<Vec<ClumpDef>>,
    /// Clump insertion commands (`[[clump.insert]]`) that place instances of a
    /// named definition into the domain.
    #[serde(default)]
    pub insert: Option<Vec<ClumpInsertConfig>>,
}

// ── Clump registry (runtime data) ──────────────────────────────────────────

/// Runtime storage for clump definitions, looked up during insertion.
pub struct ClumpRegistry {
    /// All registered clump definitions, indexed by insertion-time name lookup.
    pub defs: Vec<ClumpDef>,
}

impl ClumpRegistry {
    /// Creates an empty registry with no clump definitions.
    pub fn new() -> Self {
        ClumpRegistry { defs: Vec::new() }
    }

    /// Returns the clump definition with the given `name`, or `None` if no
    /// definition by that name has been registered.
    pub fn find(&self, name: &str) -> Option<&ClumpDef> {
        self.defs.iter().find(|d| d.name == name)
    }
}

impl Default for ClumpRegistry {
    fn default() -> Self {
        Self::new()
    }
}

// ── Quaternion utilities ─────────────────────────────────────────────────────

/// Rotate a vector by a quaternion q = [w, x, y, z].
#[inline]
pub fn quat_rotate(q: [f64; 4], v: [f64; 3]) -> [f64; 3] {
    let w = q[0];
    let qx = q[1];
    let qy = q[2];
    let qz = q[3];

    let cx = qy * v[2] - qz * v[1];
    let cy = qz * v[0] - qx * v[2];
    let cz = qx * v[1] - qy * v[0];

    [
        v[0] + 2.0 * (w * cx + qy * cz - qz * cy),
        v[1] + 2.0 * (w * cy + qz * cx - qx * cz),
        v[2] + 2.0 * (w * cz + qx * cy - qy * cx),
    ]
}

/// Cross product of two 3-vectors.
#[inline]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

// ── Legacy scalar inertia (kept for backward compatibility) ─────────────────

/// **Legacy.** Compute a single scalar moment of inertia for a clump (the
/// average of the diagonal, i.e. trace / 3 — a spherical approximation).
///
/// Kept only for backward compatibility. It discards the off-diagonal coupling
/// and anisotropy that non-spherical clumps actually have, so the integrator
/// does **not** use it; the body-creation path uses the full tensor from
/// [`compute_inertia_tensor_analytical`] / [`compute_inertia_tensor_montecarlo`]
/// instead. Prefer those for any new code.
pub fn compute_clump_inertia(spheres: &[ClumpSphereConfig], density: f64) -> (f64, f64) {
    let (mass, tensor) = compute_inertia_tensor_analytical(spheres, density);
    let avg = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 3.0;
    (mass, avg)
}

// ── Plugin ──────────────────────────────────────────────────────────────────

/// Plugin that adds multisphere/clump rigid body support to DIRT.
///
/// Registers:
/// - [`ClumpAtom`] per-atom data (body_id, body_offset)
/// - [`ClumpRegistry`] resource with clump definitions from config
/// - [`MultisphereBodyStore`] resource for rigid body state
/// - Body integration systems (Euler equations)
/// - Force aggregation + position update systems
pub struct ClumpPlugin;

impl Plugin for ClumpPlugin {
    fn dependencies(&self) -> Vec<std::any::TypeId> {
        grass_app::type_ids![dirt_atom::DemAtomPlugin]
    }

    fn build(&self, app: &mut App) {
        register_atom_data!(app, ClumpAtom::new());
        register_atom_data!(app, BodyMass::default());

        let mut registry = ClumpRegistry::new();
        let clump_config = Config::load::<ClumpTopConfig>(app, "clump");
        if let Some(defs) = clump_config.definitions {
            for def in defs {
                assert!(
                    !def.spheres.is_empty(),
                    "Clump '{}' must have at least one sphere",
                    def.name
                );
                registry.defs.push(def);
            }
        }

        app.add_resource(registry);
        app.add_resource(MultisphereBodyStore::new());
        app.add_resource(CentralForce::default());

        // Clump insertion from [[clump.insert]] config (runs after normal particle insertion)
        app.add_setup_system(
            clump_insert_atoms.label(CLUMP_INSERT),
            ScheduleSetupSet::Setup,
        );

        // Set minimum ghost cutoff for clumps BEFORE neighbor_setup computes bins.
        // neighbor_setup will use max(its_value, domain.ghost_cutoff).
        app.add_setup_system(
            extend_ghost_cutoff_for_clumps.label(CLUMP_GHOST_CUTOFF),
            ScheduleSetupSet::Setup,
        );

        // A checkpoint is loaded during setup and does not hold the body masses.
        app.add_update_system(restore_body_mass, ParticleSimScheduleSet::Setup);

        // Before any exchange, snap sub-sphere positions to body COM so they
        // wrap, leave the box and migrate together with their body.
        app.add_update_system(
            snap_subspheres_to_body_com
                .label(CLUMP_SNAP)
                .after(DECIDE_REBUILD)
                .before(PBC)
                .run_if(in_state(CommState::FullRebuild)),
            ParticleSimScheduleSet::PreExchange,
        );
        app.add_update_system(
            remove_bodies_outside_box
                .after(PBC)
                .before(CLUMP_PBC)
                .run_if(in_state(CommState::FullRebuild)),
            ParticleSimScheduleSet::PreExchange,
        );

        // Body exchange: migrate bodies whose COM left the local subdomain, only on
        // the steps that migrate atoms, so a body never leaves its sub-spheres behind.
        app.add_update_system(
            exchange_bodies
                .label(CLUMP_EXCHANGE)
                .before(EXCHANGE)
                .run_if(in_state(CommState::FullRebuild)),
            ParticleSimScheduleSet::Exchange,
        );

        // After atom exchange, restore sub-sphere positions from body state
        // (undo the snap-to-COM done before exchange).
        app.add_update_system(
            restore_subsphere_positions
                .label(CLUMP_RESTORE)
                .after(EXCHANGE),
            ParticleSimScheduleSet::Exchange,
        );

        // Affinely remap body COMs when the box RESIZES (e.g. `[deform]` erate
        // compression). `apply_deform` remaps the sub-sphere *atoms* and the box,
        // but a rigid body is driven by its COM (the sub-spheres are re-rigidified
        // from it each step), so without this the clumps ignore the compaction and
        // the shrinking box overruns them into an overlap blow-up. A no-op for pure
        // Lees–Edwards shear (tilt only, size unchanged) and for undeformed runs.
        app.add_resource(ClumpBoxState::default());
        app.add_update_system(
            remap_bodies_on_box_resize
                .label(CLUMP_REMAP)
                .before(CLUMP_INITIAL_INTEGRATION),
            ParticleSimScheduleSet::InitialIntegration,
        );

        app.add_update_system(
            start_bodies_on_shear_profile
                .after(CLUMP_REMAP)
                .before(CLUMP_INITIAL_INTEGRATION),
            ParticleSimScheduleSet::InitialIntegration,
        );

        // Body initial integration (half-kick + drift + quaternion update)
        app.add_update_system(
            integrate_bodies_initial.label(CLUMP_INITIAL_INTEGRATION),
            ParticleSimScheduleSet::InitialIntegration,
        );

        // Bodies wrap on the steps that wrap atoms. A body that wrapped between rebuilds
        // would move its sub-spheres one box length away from their neighbor list and ghosts.
        app.add_update_system(
            pbc_multisphere_bodies
                .label(CLUMP_PBC)
                .after(PBC)
                .run_if(in_state(CommState::FullRebuild)),
            ParticleSimScheduleSet::PreExchange,
        );

        // Force aggregation: sub-sphere forces → body force/torque
        // Runs in the phase after PostForce, where ghost forces are returned to their
        // owners and fixes change the force, so the body receives the final force.
        app.add_update_system(
            aggregate_clump_forces.label(CLUMP_FORCE_AGGREGATION),
            ParticleSimScheduleSet::PreFinalIntegration,
        );

        // Body final integration (half-kick after new forces)
        app.add_update_system(
            integrate_bodies_final.label(CLUMP_FINAL_INTEGRATION),
            ParticleSimScheduleSet::FinalIntegration,
        );

        // Update sub-sphere positions before exchange so atoms migrate to the
        // same rank as their body (prevents orphan sub-spheres whose forces
        // would have no local body to aggregate to).
        app.add_update_system(
            update_clump_positions.label(CLUMP_PRE_EXCHANGE_UPDATE),
            ParticleSimScheduleSet::PostInitialIntegration,
        );

        // Derive sub-sphere pos/vel from body state (end of step)
        app.add_update_system(
            update_clump_positions.label(CLUMP_POSITION_UPDATE),
            ParticleSimScheduleSet::PostFinalIntegration,
        );

        // The rigid bodies travel through a checkpoint with their sub-spheres.
        dirt_atom::require_checkpoint_loader(app, "ClumpPlugin");
        app.add_setup_system(
            restore_bodies.run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_update_system(
            attach_bodies_to_checkpoint
                .after(CLUMP_POSITION_UPDATE)
                .before(write_restart)
                .before(check_stage_end_save)
                .run_if(checkpoint_due),
            ParticleSimScheduleSet::PostFinalIntegration,
        );
        app.add_update_system(
            detach_bodies_from_checkpoint
                .after(write_restart)
                .after(check_stage_end_save)
                .before(UPDATE_CYCLE),
            ParticleSimScheduleSet::PostFinalIntegration,
        );
    }

    fn try_build(&self, app: &mut App) -> Result<(), AppError> {
        validate_clump_config(app)?;
        self.build(app);
        Ok(())
    }
}

fn validate_clump_config(app: &mut App) -> Result<(), AppError> {
    let config = Config::try_load::<ClumpTopConfig>(app, "clump")
        .map_err(|error| AppError::message(error.to_string()))?;
    let materials = app
        .get_resource_ref::<dirt_atom::MaterialTable>()
        .ok_or_else(|| AppError::message("ClumpPlugin requires DemAtomPlugin"))?;
    let defs = config.definitions.as_deref().unwrap_or_default();
    for def in defs {
        if def.spheres.is_empty() {
            return Err(AppError::message(format!(
                "Clump '{}' must have at least one sphere",
                def.name
            )));
        }
    }
    for insert in config.insert.as_deref().unwrap_or_default() {
        if !defs.iter().any(|def| def.name == insert.definition) {
            return Err(AppError::message(format!(
                "Clump definition '{}' not found",
                insert.definition
            )));
        }
        if !materials.names.iter().any(|name| name == &insert.material) {
            return Err(AppError::message(format!(
                "Material '{}' not found in [[dem.materials]]",
                insert.material
            )));
        }
        let velocity = insert.velocity.unwrap_or(0.0);
        if !velocity.is_finite() || velocity < 0.0 {
            return Err(AppError::message(format!(
                "velocity in [[clump.insert]] must be finite and non-negative, got {velocity}"
            )));
        }
        if let Some(region) = &insert.region {
            validate_clump_insertion_region(region)?;
        }
    }
    Ok(())
}

fn validate_clump_insertion_region(region: &Region) -> Result<(), AppError> {
    // Do not duplicate SOIL's geometry rules here.  The insertion system uses
    // this exact sampler, whose fallible API validates finite dimensions,
    // positive radii, bounded planes, empty boolean regions, and unsuccessful
    // rejection sampling.  A private, seeded RNG makes this preflight
    // deterministic and deliberately leaves the insertion RNG untouched.
    let mut rng = StdRng::seed_from_u64(0xC1A0_5EED);
    region.random_point_inside(&mut rng).map_err(|error| {
        AppError::message(format!(
            "[[clump.insert]] region cannot be sampled: {error}"
        ))
    })?;
    Ok(())
}

// ── Systems ─────────────────────────────────────────────────────────────────

/// Replaces the bodies inserted at setup by those of a loaded checkpoint.
fn restore_bodies(
    mut atoms: ResMut<Atom>,
    mut store: ResMut<MultisphereBodyStore>,
    particles: ParticlesWith<'_, Write<ClumpAtom>>,
    comm: Res<CommResource>,
) {
    let missing = particles.with(|mut clump| {
        let loaded = clump.take_checkpoint_bodies();
        let from_checkpoint = loaded.is_some();
        if let Some(bodies) = loaded {
            store.bodies = bodies;
        }
        let nlocal = atoms.nlocal() as usize;
        let ids: HashSet<u32> = clump.body_id[..nlocal].iter().map(|&b| b as u32).collect();
        // A rank whose checkpoint is empty still holds the bodies that setup inserted.
        store.bodies.retain(|body| ids.contains(&body.id));
        store.generate_map();
        if from_checkpoint {
            for i in (0..nlocal).filter(|&i| is_body_atom(&clump, i)) {
                atoms.inv_mass[i] = 0.0;
            }
        }
        let missing = ids.iter().filter(|&&b| b > 0 && store.map(b).is_none());
        missing.count()
    });
    let missing = comm.all_reduce_sum_f64(missing as f64);
    assert!(
        missing == 0.0,
        "the restart file has no rigid-body data for {missing} of its clumps, because an older \
         version of DIRT wrote it. Their orientation and angular momentum are lost, so the run \
         cannot be resumed. Repeat the run that wrote the file with this version."
    );
}

/// Whether SOIL may write a checkpoint at the end of this step.
fn checkpoint_due(
    restart: Option<Res<RestartConfig>>,
    run_config: Option<Res<RunConfig>>,
    run_state: Option<Res<RunState>>,
    scheduler: Res<SchedulerManager>,
) -> bool {
    let (Some(restart), Some(run_config), Some(run_state)) = (restart, run_config, run_state)
    else {
        return false;
    };
    if scheduler.index >= run_config.num_stages() {
        return false;
    }
    let stage = run_config.current_stage(scheduler.index);
    let interval = stage
        .overrides
        .get("restart_interval")
        .and_then(|interval| interval.as_integer())
        .and_then(|interval| usize::try_from(interval).ok())
        .unwrap_or(restart.interval);
    // A stage can end on any step, so one that saves at its end always counts.
    stage.save_at_end || (interval > 0 && run_state.total_cycle.is_multiple_of(interval))
}

/// Lets the next checkpoint carry the bodies of this rank.
fn attach_bodies_to_checkpoint(
    atoms: Res<Atom>,
    store: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, Write<ClumpAtom>>,
) {
    particles.with(|mut clump| clump.attach_bodies(atoms.nlocal() as usize, &store));
}

/// Removes the bodies from the per-atom data after the checkpoint.
fn detach_bodies_from_checkpoint(particles: ParticlesWith<'_, Write<ClumpAtom>>) {
    particles.with(|mut clump| clump.detach_bodies());
}

/// Extend `Domain::ghost_cutoff` by the maximum clump bounding radius.
///
/// Ensures all sub-spheres of bodies near subdomain boundaries are visible as
/// ghosts on the body-owning rank. Mirrors LIGGGHTS's `extend_cut_ghost()`.
fn extend_ghost_cutoff_for_clumps(
    clump_registry: Res<ClumpRegistry>,
    mut domain: ResMut<Domain>,
    comm: Res<CommResource>,
) {
    let mut max_r_bound: f64 = 0.0;
    for def in &clump_registry.defs {
        for sphere in &def.spheres {
            let r =
                (sphere.offset[0].powi(2) + sphere.offset[1].powi(2) + sphere.offset[2].powi(2))
                    .sqrt()
                    + sphere.radius;
            max_r_bound = max_r_bound.max(r);
        }
    }
    if max_r_bound > 0.0 {
        let extension = 2.0 * max_r_bound;
        domain.ghost_cutoff += extension;
        if comm.rank() == 0 {
            println!(
                "ClumpPlugin: extended ghost_cutoff by {:.6} (2 * R_bound={:.6}) → {:.6}",
                extension, max_r_bound, domain.ghost_cutoff
            );
        }
    }
}

/// Fills [`BodyMass`] before the first step, for atoms that came from a checkpoint.
fn restore_body_mass(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Write<BodyMass>)>,
    mut done: Local<bool>,
) {
    if !std::mem::replace(&mut *done, true) {
        particles.with(|(dem, mut bodies)| bodies.sum_shares(&atoms, &dem));
    }
}

/// Snap sub-sphere positions to their body COM before atom exchange.
///
/// A sub-sphere on the other side of a face or subdomain boundary would otherwise be
/// removed on its own, or migrate to a rank that does not hold its body.
fn snap_subspheres_to_body_com(
    mut atoms: ResMut<Atom>,
    bodies: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
) {
    particles.with(|clump| {
        let nlocal = atoms.nlocal() as usize;
        for i in 0..nlocal {
            if i >= clump.body_id.len() {
                break;
            }
            let bid = clump.body_id[i] as u32;
            if bid == 0 {
                continue;
            }
            if let Some(body_idx) = bodies.map(bid) {
                let com = bodies.bodies[body_idx].com_pos;
                atoms.pos[i] = [com[0] as Real, com[1] as Real, com[2] as Real];
            }
        }
    });
}

/// Removes the bodies whose sub-spheres left the box through a non-periodic face.
fn remove_bodies_outside_box(
    atoms: Res<Atom>,
    mut store: ResMut<MultisphereBodyStore>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    domain: Res<Domain>,
) {
    if store.bodies.is_empty() || (0..3).all(|d| domain.is_periodic(d)) {
        return;
    }
    particles.with(|clump| {
        let local = &clump.body_id[..atoms.nlocal() as usize];
        let ids: HashSet<u32> = local.iter().map(|&id| id as u32).collect();
        store.bodies.retain(|body| ids.contains(&body.id));
        store.generate_map();
    });
}

/// Restore sub-sphere positions from body state after atom exchange.
///
/// Undoes the snap-to-COM and sets correct offset positions, velocities, and angular velocities.
/// Also regenerates the body ID→index map after body exchange.
///
/// Stops the run if a clump is not together on this rank: a sphere without its body would get no
/// forces and would not move with it.
fn restore_subsphere_positions(
    mut atoms: ResMut<Atom>,
    mut bodies: ResMut<MultisphereBodyStore>,
    particles: ParticlesWith<'_, (Read<ClumpAtom>, Write<DemAtom>)>,
    comm: Option<Res<CommResource>>,
    run_state: Option<Res<RunState>>,
) {
    bodies.generate_map();
    let stop = |what: String| -> ! {
        let rank = comm.as_ref().map_or(0, |comm| comm.rank());
        let step = run_state.as_ref().map_or(0, |state| state.total_cycle);
        panic!(
            "{what} on rank {rank} in step {step}. The body and all spheres of a clump must be on \
             the same rank. Either single spheres or bodies were removed or moved, or this is a \
             fault of DIRT."
        );
    };
    let mut spheres_here = vec![0; bodies.bodies.len()];
    particles.with(|(clump, mut dem)| {
        let nlocal = atoms.nlocal() as usize;
        for i in 0..nlocal {
            if i >= clump.body_id.len() {
                break;
            }
            let bid = clump.body_id[i] as u32;
            if bid == 0 {
                continue;
            }
            let Some(body_idx) = bodies.map(bid) else {
                stop(format!(
                    "sphere {} of clump {bid} is without its body",
                    atoms.tag[i]
                ));
            };
            spheres_here[body_idx] += 1;
            let body = &bodies.bodies[body_idx];
            let rotated = quat_rotate(body.quaternion, clump.body_offset[i]);
            atoms.pos[i] = [
                (body.com_pos[0] + rotated[0]) as Real,
                (body.com_pos[1] + rotated[1]) as Real,
                (body.com_pos[2] + rotated[2]) as Real,
            ];
            let omega_cross_r = cross(body.omega, rotated);
            atoms.vel[i] = [
                (body.com_vel[0] + omega_cross_r[0]) as Real,
                (body.com_vel[1] + omega_cross_r[1]) as Real,
                (body.com_vel[2] + omega_cross_r[2]) as Real,
            ];
            dem.omega[i] = body.omega;
        }
    });
    for (body, here) in bodies.bodies.iter().zip(spheres_here) {
        let all = body.num_spheres();
        if here != all {
            stop(format!(
                "clump {} has only {here} of its {all} spheres",
                body.id
            ));
        }
    }
}

/// Initial half-step: integrate all rigid bodies (Euler equations).
fn integrate_bodies_initial(atoms: Res<Atom>, mut bodies: ResMut<MultisphereBodyStore>) {
    let dt = atoms.dt;
    for body in &mut bodies.bodies {
        body::integrate_body_initial(body, dt);
    }
}

/// Final half-step: integrate all rigid bodies after new forces.
fn integrate_bodies_final(atoms: Res<Atom>, mut bodies: ResMut<MultisphereBodyStore>) {
    let dt = atoms.dt;
    for body in &mut bodies.bodies {
        body::integrate_body_final(body, dt);
    }
}

/// Tracks the box bounds seen on the previous step so `remap_bodies_on_box_resize`
/// can detect a resize and apply the matching affine COM transform.
#[derive(Default)]
pub struct ClumpBoxState {
    prev_low: [f64; 3],
    prev_size: [f64; 3],
    initialized: bool,
}

/// Affinely remap rigid-body COMs when the simulation box is resized by
/// `[deform]` (erate/vel/final). `apply_deform` moves the sub-sphere atoms and
/// the box each step, but a clump's motion is carried by its COM (the sub-spheres
/// are re-rigidified from `COM + R·offset` afterwards), so the box change must be
/// applied to the COM too — using the *same* centered-affine map as the atom
/// remap: `com' = new_center + (com − old_center)·(new_size/old_size)`.
///
/// Size-preserving deformation (Lees–Edwards xy shear tilts the box but keeps each
/// edge length) yields `scale = 1` on every axis → exact no-op, so shear and
/// undeformed runs are untouched (no numerical drift). With `remap = false` only the faces move.
fn remap_bodies_on_box_resize(
    mut bodies: ResMut<MultisphereBodyStore>,
    domain: Res<Domain>,
    deform: Option<Res<DeformState>>,
    mut state: ResMut<ClumpBoxState>,
) {
    let new_low = domain.boundaries_low;
    let new_size = domain.size;
    if !state.initialized {
        state.prev_low = new_low;
        state.prev_size = new_size;
        state.initialized = true;
        // The first step has already changed the box. Every style moves the faces by the same
        // amount in each step of a stage, also if a resumed run is in the middle of one.
        if let Some(deform) = deform.as_ref().filter(|deform| deform.step > 0) {
            let undone = 1.0 / deform.step as f64;
            for (d, axis) in deform.axes.iter().enumerate() {
                if let Some(axis) = axis {
                    let high = new_low[d] + new_size[d];
                    let low = new_low[d] - (new_low[d] - axis.lo_0) * undone;
                    state.prev_low[d] = low;
                    state.prev_size[d] = high - (high - axis.hi_0) * undone - low;
                }
            }
        }
    }
    let remap = deform.is_none_or(|deform| deform.remap);
    for d in (0..3).filter(|_| remap) {
        let old_size = state.prev_size[d];
        if old_size <= 0.0 || (new_size[d] - old_size).abs() <= 1e-15 * old_size {
            continue; // axis unchanged (shear / no deform)
        }
        let old_center = state.prev_low[d] + 0.5 * old_size;
        let new_center = new_low[d] + 0.5 * new_size[d];
        let scale = new_size[d] / old_size;
        for body in &mut bodies.bodies {
            body.com_pos[d] = new_center + (body.com_pos[d] - old_center) * scale;
        }
    }
    state.prev_low = new_low;
    state.prev_size = new_size;
}

/// Gives the bodies the velocity profile that `DeformPlugin` gives the atoms when a shear starts.
///
/// The atom velocities of a clump follow from its body, so the profile must be added to the body,
/// at its center of mass. As for spheres, a later stage adds only the change of the shear rate, a
/// run resumed during a shear adds nothing, and the bodies get no spin, although the flow itself
/// rotates at half the shear rate. A body whose spheres are all frozen or pinned stays where it is.
fn start_bodies_on_shear_profile(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    fixes: Option<Res<FixesRegistry>>,
    pins: Option<Res<PinRegistry>>,
    groups: Option<Res<GroupRegistry>>,
    mut bodies: ResMut<MultisphereBodyStore>,
    domain: Res<Domain>,
    deform: Option<Res<DeformState>>,
) {
    let change = deform.map_or(0.0, |deform| deform.shear_added);
    if change != 0.0 {
        let center = 0.5 * (domain.boundaries_low[1] + domain.boundaries_high[1]);
        let freezes = fixes.iter().flat_map(|fixes| &fixes.freezes);
        let pins = pins.iter().flat_map(|pins| &pins.pins);
        let names = freezes.map(|f| &f.group).chain(pins.map(|p| &p.group));
        let holding: Vec<&Group> = groups
            .iter()
            .flat_map(|groups| names.clone().map(|name| groups.expect(name)))
            .collect();
        let is_free = |&i: &usize| !holding.iter().any(|group| group.mask.get(i) == Some(&true));
        let free: HashSet<u32> = particles.with(|clump| {
            let local = (0..atoms.nlocal() as usize).filter(is_free);
            local.map(|i| clump.body_id[i] as u32).collect()
        });
        for body in &mut bodies.bodies {
            if !free.contains(&body.id) {
                continue;
            }
            body.com_vel[0] += change * (body.com_pos[1] - center);
        }
    }
}

/// Position of the spheres of every body while they are snapped to its centre of mass.
///
/// SOIL wraps and sends the spheres by these rounded positions, so the body must go by them too: in
/// single precision its own position can lie on the other side of a face or border.
fn snapped_positions(
    atoms: &Atom,
    bodies: &MultisphereBodyStore,
    particles: &ParticlesWith<'_, Read<ClumpAtom>>,
) -> Vec<[f64; 3]> {
    let stored = |pos: [f64; 3]| pos.map(|x| x as Real as f64);
    let coms = bodies.bodies.iter().map(|body| stored(body.com_pos));
    let mut positions: Vec<_> = coms.collect();
    particles.with(|clump| {
        for i in 0..atoms.nlocal() as usize {
            if let Some(body) = bodies.map(clump.body_id[i] as u32) {
                positions[body] = atoms.pos[i].map(|x| x as f64);
            }
        }
    });
    positions
}

/// Moves every body to the periodic image that its spheres were wrapped to, and counts its image
/// flags.
///
/// Triclinic (Lees–Edwards) boxes wrap the COM in fractional (lamda) coordinates —
/// so a gradient (y) crossing picks up the box x-tilt automatically — and apply the
/// streaming-velocity remap to the COM velocity only (a uniform translation of a
/// rigid body, adding no spurious spin; the body wraps as a unit so it never tears).
fn pbc_multisphere_bodies(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    mut bodies: ResMut<MultisphereBodyStore>,
    domain: Res<Domain>,
) {
    let positions = snapped_positions(&atoms, &bodies, &particles);
    let periodic = domain.periodic_flags();
    for (body, position) in bodies.bodies.iter_mut().zip(positions) {
        if domain.triclinic {
            let mut lam = domain.x2lamda(body.com_pos);
            let target = domain.x2lamda(position);
            let mut shift = [0.0; 3];
            for d in (0..3).filter(|&d| periodic[d]) {
                shift[d] = (lam[d] - target[d]).round();
                lam[d] -= shift[d];
                body.image[d] += shift[d] as i32;
            }
            body.com_pos = domain.lamda2x(lam);
            for d in 0..3 {
                body.com_vel[d] -= shift[1] * domain.boundary_vel[d];
            }
        } else {
            for d in (0..3).filter(|&d| periodic[d]) {
                let shift = ((body.com_pos[d] - position[d]) / domain.size[d]).round();
                body.com_pos[d] -= shift * domain.size[d];
                body.image[d] += shift as i32;
            }
        }
    }
}

/// Sends each body to the rank that owns the position of its spheres, where [`soil_core::exchange`]
/// will send them.
///
/// A body goes towards the nearest periodic image of that rank's subdomain first. If that is the
/// long way round, which SOIL avoids for the spheres, it is passed on until it arrives.
#[cfg(feature = "mpi_backend")]
fn exchange_bodies(
    comm: Res<CommResource>,
    topo: Res<CommTopology>,
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<ClumpAtom>>,
    mut bodies: ResMut<MultisphereBodyStore>,
    domain: Res<Domain>,
) {
    let decomp = comm.processor_decomposition();
    if decomp == [1; 3] {
        return;
    }
    let positions = snapped_positions(&atoms, &bodies, &particles);
    let mut bodies_here: Vec<_> = std::mem::take(&mut bodies.bodies)
        .into_iter()
        .zip(positions)
        .collect();

    for dim in (0..3).filter(|&dim| decomp[dim] > 1) {
        let neighbors = [0, 1].map(|side| topo.swap_directions[side][dim]);
        let periodic = domain.is_periodic(dim);
        let (low, high, size) = if domain.triclinic {
            (domain.sub_lamda_low[dim], domain.sub_lamda_high[dim], 1.0)
        } else {
            let (low, high) = (domain.sub_domain_low[dim], domain.sub_domain_high[dim]);
            (low, high, domain.size[dim])
        };
        for pass in 0..decomp[dim] {
            let (stay, leave): (Vec<_>, Vec<_>) = bodies_here
                .into_iter()
                .partition(|(_, position)| domain.owns_along(*position)[dim]);
            bodies_here = stay;
            // The first pass is always needed, and usually the only one.
            if pass > 0 && comm.all_reduce_sum_f64(leave.len() as f64) == 0.0 {
                break;
            }
            let mut buffers = [Vec::new(), Vec::new()];
            let mut counts = [0.0; 2];
            for (body, position) in leave {
                let x = if domain.triclinic {
                    domain.x2lamda(position)[dim]
                } else {
                    position[dim]
                };
                let below = if !periodic {
                    x < low
                } else if pass == 0 {
                    let offset = x - 0.5 * (low + high);
                    offset - size * (offset / size).round() < 0.0
                } else {
                    false
                };
                let side = usize::from(!below);
                counts[side] += 1.0;
                body.pack(&mut buffers[side]);
                buffers[side].extend(position);
            }
            for side in 0..2 {
                buffers[side].push(counts[side]);
                let (to, from) = (neighbors[side], neighbors[1 - side]);
                let message = match (to != -1, from != -1) {
                    (true, true) => comm.sendrecv_f64(to, &buffers[side], from),
                    (true, false) => {
                        comm.send_f64(to, &buffers[side]);
                        continue;
                    }
                    (false, true) => comm.recv_f64(from),
                    (false, false) => continue,
                };
                unpack_bodies_from_msg(&message, &mut bodies_here);
            }
        }
    }

    bodies.bodies = bodies_here.into_iter().map(|(body, _)| body).collect();
    bodies.generate_map();
}

/// Unpacks bodies, each followed by the position of its spheres, from a message of another rank.
#[cfg(feature = "mpi_backend")]
fn unpack_bodies_from_msg(msg: &[f64], bodies: &mut Vec<(MultisphereBody, [f64; 3])>) {
    let (count, data) = msg.split_last().expect("the number of bodies");
    let mut pos = 0;
    for _ in 0..*count as usize {
        let (body, consumed) = MultisphereBody::unpack(&data[pos..]);
        pos += consumed;
        bodies.push((body, [data[pos], data[pos + 1], data[pos + 2]]));
        pos += 3;
    }
}

/// No-op body exchange for single-process builds.
#[cfg(not(feature = "mpi_backend"))]
fn exchange_bodies() {}

/// Removes the central force of pinned atoms, whose `Atom::force` SOIL's `[[pin]]` has zeroed.
fn release_pinned(central: &mut CentralForce, pins: &PinRegistry, groups: &GroupRegistry) {
    for pin in &pins.pins {
        for (i, &pinned) in groups.expect(&pin.group).mask.iter().enumerate() {
            if pinned {
                central.remove(i);
            }
        }
    }
}

/// Aggregate forces from sub-sphere atoms onto their parent body.
///
/// For each sub-sphere with `body_id > 0`:
/// - Accumulate force onto body
/// - Compute torque: `r × F` where `r` is the rotated body offset and `F` excludes the
///   atom's [`CentralForce`], which acts at the centre of mass
/// - Accumulate sub-sphere contact torque onto body
/// - Zero sub-sphere force and torque
pub fn aggregate_clump_forces(
    mut atoms: ResMut<Atom>,
    mut bodies: ResMut<MultisphereBodyStore>,
    particles: ParticlesWith<'_, (Write<DemAtom>, Optional<Read<ClumpAtom>>)>,
    mut central: Option<ResMut<CentralForce>>,
    pins: Option<Res<PinRegistry>>,
    groups: Option<Res<GroupRegistry>>,
) {
    if let (Some(central), Some(pins), Some(groups)) = (&mut central, &pins, &groups) {
        release_pinned(central, pins, groups);
    }
    particles.with(|(mut dem, clump)| {
        let clump = match clump {
            Some(c) => c,
            None => return,
        };

        // Zero body accumulators
        for body in &mut bodies.bodies {
            body.zero_accumulators();
        }

        let nlocal = atoms.nlocal() as usize;

        // Collect contributions to avoid borrow conflicts
        struct Contrib {
            body_idx: usize,
            force: [f64; 3],
            torque: [f64; 3],
            atom_idx: usize,
        }

        let mut contribs = Vec::new();

        for i in 0..nlocal {
            if i >= clump.body_id.len() {
                break;
            }
            let bid = clump.body_id[i] as u32;
            if bid == 0 {
                continue;
            }

            let body_idx = match bodies.map(bid) {
                Some(idx) => idx,
                None => continue,
            };

            let body = &bodies.bodies[body_idx];

            // r = rotated body_offset (current space-frame displacement)
            let rotated = quat_rotate(body.quaternion, clump.body_offset[i]);

            let f_raw = atoms.force[i];
            let f = [f_raw[0] as f64, f_raw[1] as f64, f_raw[2] as f64];
            let at_centre = central.as_ref().map_or([0.0; 3], |c| c.get(i));
            let at_sphere = std::array::from_fn(|d| (f_raw[d] - at_centre[d]) as f64);
            let torque_from_force = cross(rotated, at_sphere);

            let sub_torque = if i < dem.torque.len() {
                dem.torque[i]
            } else {
                [0.0; 3]
            };

            contribs.push(Contrib {
                body_idx,
                force: f,
                torque: [
                    torque_from_force[0] + sub_torque[0],
                    torque_from_force[1] + sub_torque[1],
                    torque_from_force[2] + sub_torque[2],
                ],
                atom_idx: i,
            });
        }

        // Apply contributions to bodies
        for c in &contribs {
            let body = &mut bodies.bodies[c.body_idx];
            for d in 0..3 {
                body.force[d] += c.force[d];
                body.torque[d] += c.torque[d];
            }
        }

        // Zero sub-sphere forces and torques
        for c in &contribs {
            atoms.force[c.atom_idx] = [0.0; 3];
            if c.atom_idx < dem.torque.len() {
                dem.torque[c.atom_idx] = [0.0; 3];
            }
        }
        if let Some(central) = &mut central {
            central.clear();
        }
    });
}

/// Derive sub-sphere positions, velocities, and angular velocities from body state.
///
/// For each sub-sphere: `pos = COM + q * body_offset`, `vel = COM_vel + omega × (q * offset)`,
/// `omega = body.omega` (rigid body constraint — all sub-spheres share the body angular velocity).
pub fn update_clump_positions(
    mut atoms: ResMut<Atom>,
    bodies: Res<MultisphereBodyStore>,
    particles: ParticlesWith<'_, (Write<DemAtom>, Optional<Read<ClumpAtom>>)>,
) {
    particles.with(|(mut dem, clump)| {
        let clump = match clump {
            Some(c) => c,
            None => return,
        };

        let nlocal = atoms.nlocal() as usize;

        struct SubUpdate {
            idx: usize,
            pos: [f64; 3],
            vel: [f64; 3],
            omega: [f64; 3],
        }

        let mut updates: Vec<SubUpdate> = Vec::new();

        for i in 0..nlocal {
            if i >= clump.body_id.len() {
                break;
            }
            let bid = clump.body_id[i] as u32;
            if bid == 0 {
                continue;
            }

            let body_idx = match bodies.map(bid) {
                Some(idx) => idx,
                None => continue,
            };

            let body = &bodies.bodies[body_idx];
            let rotated = quat_rotate(body.quaternion, clump.body_offset[i]);

            let new_pos = [
                body.com_pos[0] + rotated[0],
                body.com_pos[1] + rotated[1],
                body.com_pos[2] + rotated[2],
            ];

            let omega_cross_r = cross(body.omega, rotated);
            let new_vel = [
                body.com_vel[0] + omega_cross_r[0],
                body.com_vel[1] + omega_cross_r[1],
                body.com_vel[2] + omega_cross_r[2],
            ];

            updates.push(SubUpdate {
                idx: i,
                pos: new_pos,
                vel: new_vel,
                omega: body.omega,
            });
        }

        for u in updates {
            atoms.pos[u.idx] = [u.pos[0] as Real, u.pos[1] as Real, u.pos[2] as Real];
            atoms.vel[u.idx] = [u.vel[0] as Real, u.vel[1] as Real, u.vel[2] as Real];
            dem.omega[u.idx] = u.omega;
        }
    });
}

// ── Clump insertion from config ──────────────────────────────────────────────

/// What every rank knows about the particles inserted so far on all ranks.
struct Inserted {
    /// Position and cutoff radius of each sphere.
    spheres: Vec<([f64; 3], f64)>,
    next_tag: u32,
    next_body: u32,
    /// Whether this rank prints messages.
    prints: bool,
}

impl Inserted {
    /// Collects the particles and bodies that all ranks hold.
    fn gather(comm: &CommResource, atoms: &Atom, bodies: &MultisphereBodyStore) -> Self {
        let mut rows: Vec<f64> = (0..atoms.len())
            .flat_map(|i| {
                let [x, y, z] = atoms.pos[i];
                [x, y, z, atoms.cutoff_radius[i]].map(|value| value as f64)
            })
            .collect();
        if comm.rank() == 0 {
            for rank in 1..comm.size() {
                rows.extend(comm.recv_f64(rank));
            }
            for rank in 1..comm.size() {
                comm.send_f64(rank, &rows);
            }
        } else {
            comm.send_f64(0, &rows);
            rows = comm.recv_f64(0);
        }
        let max_tag = -comm.all_reduce_min_f64(-(atoms.get_max_tag() as f64));
        Inserted {
            spheres: rows
                .chunks_exact(4)
                .map(|row| ([row[0], row[1], row[2]], row[3]))
                .collect(),
            next_tag: max_tag as u32 + 1,
            next_body: comm.all_reduce_sum_f64(bodies.bodies.len() as f64) as u32 + 1,
            prints: comm.rank() == 0,
        }
    }
}

fn distance_sq(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let [x, y, z] = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    x * x + y * y + z * z
}

/// Finds the spheres of [`Inserted`] near a new clump.
struct SphereCells {
    pbc: PeriodicBox,
    cell_size: f64,
    /// The spheres where they are, and moved into the box through its periodic faces.
    inside: SpatialHash,
    wrapped: SpatialHash,
}

impl SphereCells {
    fn new(
        domain: &Domain,
        placed: &Inserted,
        def: &ClumpDef,
        cutoff_padding: f64,
        eff_radius: f64,
    ) -> Self {
        let own = def.spheres.iter();
        let own = own.map(|sphere| atom_cutoff(sphere.radius, cutoff_padding) as f64);
        let largest = placed.spheres.iter().map(|sphere| sphere.1).chain(own);
        let cell_size = eff_radius + largest.fold(0.0, f64::max);
        let mut cells = SphereCells {
            pbc: PeriodicBox::from_domain(domain),
            cell_size,
            inside: SpatialHash::new(cell_size),
            wrapped: SpatialHash::new(cell_size),
        };
        cells.add(placed, 0);
        cells
    }

    /// Adds the spheres of `placed` from index `first` on.
    fn add(&mut self, placed: &Inserted, first: usize) {
        for (i, (center, _)) in placed.spheres.iter().enumerate().skip(first) {
            self.inside.insert(i, center);
            self.wrapped.insert(i, &self.pbc.wrap(center));
        }
    }

    /// Whether a sphere of `radius` at `pos` touches another one, without periodic images.
    fn touch_inside(&self, pos: &[f64; 3], radius: f64, placed: &Inserted) -> bool {
        self.inside.near(pos).any(|i| {
            let (center, cutoff_radius) = &placed.spheres[i];
            let min_d = radius + cutoff_radius;
            distance_sq(pos, center) < min_d * min_d
        })
    }

    /// Whether a sphere of the clump at `com` touches an image of another one.
    fn touch_across_faces(&self, com: &[f64; 3], def: &ClumpDef, placed: &Inserted) -> bool {
        def.spheres.iter().any(|sphere| {
            let pos = std::array::from_fn(|d| com[d] + sphere.offset[d]);
            let pos = self.pbc.wrap(&pos);
            let touches = |at: &[f64; 3]| {
                self.wrapped.near(at).any(|i| {
                    let (center, cutoff_radius) = &placed.spheres[i];
                    let min_d = sphere.radius + cutoff_radius;
                    distance_sq(at, &self.pbc.wrap(center)) < min_d * min_d
                })
            };
            touches(&pos) || self.pbc.images(&pos, self.cell_size).any(|at| touches(&at))
        })
    }
}

/// Whether a clump of this shape can overlap its own images through the periodic faces.
///
/// Contact is allowed, so lengths are shortened by more than the round-off of the box size.
fn overlaps_own_image(def: &ClumpDef, random_orientation: bool, domain: &Domain) -> bool {
    const CONTACT: f64 = 1.0 - 1.0e-9;
    let sizes = [0, 1, 2].map(|d| Some(domain.size[d]).filter(|_| domain.is_periodic(d)));
    let pairs = || {
        def.spheres
            .iter()
            .flat_map(|a| def.spheres.iter().map(move |b| (a, b)))
    };
    let longest = pairs()
        .map(|(a, b)| distance_sq(&a.offset, &b.offset).sqrt() + a.radius + b.radius)
        .fold(0.0, f64::max)
        * CONTACT;
    if random_orientation {
        return sizes.iter().flatten().any(|&size| size < longest);
    }
    let boxes = sizes.map(|size| size.map_or(0, |size| (longest / size).ceil() as i32));
    let [x, y, z] = boxes.map(|n| -n..=n);
    let images = x.flat_map(|i| {
        let z = z.clone();
        y.clone()
            .flat_map(move |j| z.clone().map(move |k| [i, j, k]))
    });
    images.filter(|image| *image != [0; 3]).any(|image| {
        let shift = |d: usize| f64::from(image[d]) * domain.size[d];
        pairs().any(|(a, b)| {
            let at = std::array::from_fn(|d| b.offset[d] + shift(d));
            distance_sq(&a.offset, &at) < (CONTACT * (a.radius + b.radius)).powi(2)
        })
    })
}

/// Whether this rank stores a clump inserted at `com`; exactly one does.
///
/// It is the owner of the periodic image in the box or tilted cell, or of the nearest position in it
/// if the clump lies beyond a face that is not periodic.
fn owns_clump(domain: &Domain, com: [f64; 3]) -> bool {
    if domain.triclinic {
        return domain.owns(nearest_in_cell(domain, com));
    }
    domain.owns(std::array::from_fn(|d| {
        let (low, high) = (domain.boundaries_low[d], domain.boundaries_high[d]);
        let boxes = if domain.is_periodic(d) {
            ((com[d] - low) / domain.size[d]).floor()
        } else {
            0.0
        };
        // The box ends just below its upper face.
        (com[d] - boxes * domain.size[d]).clamp(low, high.next_down())
    }))
}

/// Setup system: insert clumps from `[[clump.insert]]` config blocks.
///
/// For each insertion block, looks up the named clump definition from the
/// [`ClumpRegistry`], then inserts `count` clumps at random non-overlapping
/// positions within the specified region, also with regard to periodic faces. Every rank draws the same clumps and
/// stores the ones it owns, so the result does not depend on the rank layout.
fn clump_insert_atoms(
    comm: Res<CommResource>,
    domain: Res<Domain>,
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    clump_registry: Res<ClumpRegistry>,
    mut body_store: ResMut<MultisphereBodyStore>,
    clump_config: Res<ClumpTopConfig>,
    material_table: Res<dirt_atom::MaterialTable>,
    scheduler_manager: Res<SchedulerManager>,
    mut report: Option<ResMut<StartReport>>,
) {
    // Setup systems re-run at the start of every `[[run]]` stage. Clumps must be
    // inserted only once, at the first stage — otherwise each subsequent stage
    // (e.g. compress, shear) would insert another `count` clumps (and, with a
    // now-tight box, spin in the non-overlapping-placement retry loop). This
    // mirrors the stage-0 guard in `dem_insert_atoms` for `[[particles.insert]]`.
    if scheduler_manager.index != 0 {
        return;
    }

    let inserts = match clump_config.insert {
        Some(ref v) => v,
        None => return,
    };

    // Only the plugin that inserts single particles prints the report.
    let mut unprinted = StartReport::default();
    let report = report.as_deref_mut().unwrap_or(&mut unprinted);
    let mut placed = Inserted::gather(&comm, &atoms, &body_store);
    for (index, insert) in inserts.iter().enumerate() {
        let def = clump_registry.find(&insert.definition).unwrap_or_else(|| {
            panic!(
                "Clump definition '{}' not found. Available: {:?}",
                insert.definition,
                clump_registry
                    .defs
                    .iter()
                    .map(|d| &d.name)
                    .collect::<Vec<_>>()
            );
        });

        // Resolve material index
        let mat_idx = material_table
            .names
            .iter()
            .position(|n| n == &insert.material)
            .unwrap_or_else(|| {
                panic!(
                    "Material '{}' not found in [[dem.materials]]",
                    insert.material
                );
            }) as u32;
        let cutoff_padding = material_table.liquid_bridge_cutoff_padding(mat_idx);

        // Compute effective radius for overlap checks (max sub-sphere extent from COM)
        let eff_radius = def
            .spheres
            .iter()
            .map(|s| {
                let d = (s.offset[0].powi(2) + s.offset[1].powi(2) + s.offset[2].powi(2)).sqrt();
                d + s.radius
            })
            .fold(0.0_f64, f64::max);

        if insert.region.is_none() && insert.count > 0 {
            for d in 0..3 {
                assert!(
                    domain.size[d] > 2.0 * eff_radius,
                    "the box is too small for clump '{}' on axis {d}: its size {} must exceed \
                     twice the bounding radius {eff_radius}; set `region` in [[clump.insert]] to \
                     place the clump anyway",
                    insert.definition,
                    domain.size[d],
                );
            }
        }

        assert!(
            insert.count == 0 || !overlaps_own_image(def, insert.random_orientation, &domain),
            "[[clump.insert]] clump '{}' {} overlap itself through a periodic face, because it is \
             longer than the box. {}",
            insert.definition,
            if insert.random_orientation {
                "could"
            } else {
                "would"
            },
            if insert.random_orientation {
                "Enlarge the box, shorten the clump, or set `random_orientation = false`."
            } else {
                "Enlarge the box, or turn the clump along a longer axis."
            },
        );

        // Determine insertion region
        let region = insert.region.clone().unwrap_or_else(|| Region::Block {
            min: [
                domain.boundaries_low[0] + eff_radius,
                domain.boundaries_low[1] + eff_radius,
                domain.boundaries_low[2] + eff_radius,
            ],
            max: [
                domain.boundaries_high[0] - eff_radius,
                domain.boundaries_high[1] - eff_radius,
                domain.boundaries_high[2] - eff_radius,
            ],
        });

        let mut rng = clump_insert_rng(insert);
        let (inserted, dropped) = insert_clumps_with_rng(
            &mut atoms,
            &registry,
            &mut body_store,
            def,
            insert,
            mat_idx,
            cutoff_padding,
            eff_radius,
            &region,
            &mut placed,
            &domain,
            |com| owns_clump(&domain, com),
            &mut rng,
        );

        if comm.rank() == 0 {
            println!(
                "ClumpInsert: inserted {} '{}' clumps (eff_r={:.4}mm, rho={}, mat='{}')",
                kept_of(inserted - dropped, insert.count),
                insert.definition,
                eff_radius * 1000.0,
                insert.density,
                insert.material,
            );
        }
        let name = format!(
            "[[clump.insert]] block {} ('{}')",
            index + 1,
            insert.definition
        );
        report.warn_if_outside(&name, dropped, inserted, "clumps");
        report.warn_if_full(&name, inserted, insert.count, "clumps");
    }
    unprinted.print(&comm);
}

fn clump_insert_rng(insert: &ClumpInsertConfig) -> StdRng {
    StdRng::seed_from_u64(insert.seed.unwrap_or(0))
}

#[allow(clippy::too_many_arguments)]
fn insert_clumps_with_rng<R: Rng>(
    atoms: &mut Atom,
    registry: &AtomDataRegistry,
    body_store: &mut MultisphereBodyStore,
    def: &ClumpDef,
    insert: &ClumpInsertConfig,
    mat_idx: u32,
    cutoff_padding: f64,
    eff_radius: f64,
    region: &Region,
    placed: &mut Inserted,
    domain: &Domain,
    owns: impl Fn([f64; 3]) -> bool,
    rng: &mut R,
) -> (u32, u32) {
    let min_sep = 2.0 * eff_radius * 1.05; // 5% margin
    let mut com_positions: Vec<[f64; 3]> = Vec::new();
    let mut com_cells = SpatialHash::new(min_sep);
    let mut spheres = SphereCells::new(domain, placed, def, cutoff_padding, eff_radius);
    let mut inserted = 0u32;
    let mut dropped = 0u32;
    let mut attempts = 0u64;
    let max_attempts = insert.count as u64 * 1_000_000;

    while inserted < insert.count && attempts < max_attempts {
        attempts += 1;
        if is_long_placement(attempts) && placed.prints {
            println!(
                "ClumpInsert: still placing '{}' clumps, {inserted} of {} so far",
                insert.definition, insert.count
            );
        }
        let pos = region.random_point_inside(rng).unwrap_or_else(|e| {
            panic!("ClumpPlugin preflight should reject invalid insertion regions: {e}")
        });

        // The bounding sphere must be clear of all spheres, and further from this block's clumps
        let near_clump = |i: usize| distance_sq(&pos, &com_positions[i]) < min_sep * min_sep;
        if com_cells.near(&pos).any(near_clump) || spheres.touch_inside(&pos, eff_radius, placed) {
            continue;
        }

        // Optional per-clump random orientation: rotate the definition's offsets
        // by a uniformly random unit quaternion (Shoemake).
        let rotated_def;
        let def: &ClumpDef = if insert.random_orientation {
            let u1 = rng.random_range(0.0..1.0f64);
            let u2 = rng.random_range(0.0..1.0f64);
            let u3 = rng.random_range(0.0..1.0f64);
            let two_pi = std::f64::consts::TAU;
            let q = [
                (1.0 - u1).sqrt() * (two_pi * u2).sin(),
                (1.0 - u1).sqrt() * (two_pi * u2).cos(),
                u1.sqrt() * (two_pi * u3).sin(),
                u1.sqrt() * (two_pi * u3).cos(),
            ];
            rotated_def = ClumpDef {
                name: def.name.clone(),
                spheres: def
                    .spheres
                    .iter()
                    .map(|s| ClumpSphereConfig {
                        offset: quat_rotate(q, s.offset),
                        radius: s.radius,
                    })
                    .collect(),
            };
            &rotated_def
        } else {
            def
        };

        // Generate velocity
        let vel = if let Some(v_mag) = insert.velocity.filter(|&v| v > 0.0) {
            [
                rng.random_range(-v_mag..v_mag),
                rng.random_range(-v_mag..v_mag),
                rng.random_range(-v_mag..v_mag),
            ]
        } else {
            [0.0; 3]
        };

        // Through a periodic face, only the spheres themselves must not touch
        if spheres.touch_across_faces(&pos, def, placed) {
            continue;
        }

        if owns(pos) {
            try_insert_clump_with_cutoff_padding(
                atoms,
                registry,
                body_store,
                def,
                pos,
                vel,
                insert.density,
                mat_idx,
                cutoff_padding,
                placed.next_body,
                placed.next_tag,
            )
            .expect("validated clump configuration must accept transactional rows");
        }

        com_cells.insert(com_positions.len(), &pos);
        com_positions.push(pos);
        let first = placed.spheres.len();
        placed.spheres.extend(def.spheres.iter().map(|sphere| {
            let center = std::array::from_fn(|d| (pos[d] + sphere.offset[d]) as Real as f64);
            (center, atom_cutoff(sphere.radius, cutoff_padding) as f64)
        }));
        spheres.add(placed, first);
        placed.next_body += 1;
        placed.next_tag += def.spheres.len() as u32;
        inserted += 1;
        // A clump whose centre lies beyond a fixed face is removed before the first step. A
        // shrink-wrapped box grows around it.
        dropped += u32::from((0..3).any(|d| {
            let outside = pos[d] < domain.boundaries_low[d] || pos[d] >= domain.boundaries_high[d];
            outside && !domain.is_periodic(d) && !domain.is_shrink_wrap(d)
        }));
    }

    (inserted, dropped)
}

// ── Clump insertion helper ──────────────────────────────────────────────────

/// Insert a single clump at the given COM position.
///
/// Creates N sub-sphere atoms and one [`MultisphereBody`] entry.
/// No parent atom is created — the body resource holds COM state.
///
/// Returns the number of atoms inserted (N sub-spheres).
pub fn insert_clump(
    atoms: &mut Atom,
    registry: &AtomDataRegistry,
    body_store: &mut MultisphereBodyStore,
    def: &ClumpDef,
    com_pos: [f64; 3],
    com_vel: [f64; 3],
    density: f64,
    atom_type: u32,
    clump_id: u32,
) -> usize {
    let first_tag = atoms.get_max_tag() + 1;
    try_insert_clump_with_cutoff_padding(
        atoms, registry, body_store, def, com_pos, com_vel, density, atom_type, 0.0, clump_id,
        first_tag,
    )
    .expect("registered clump rows must accept transactional insertion")
}

/// Cutoff radius of the atom that represents a sub-sphere.
fn atom_cutoff(radius: f64, cutoff_padding: f64) -> Real {
    (radius + cutoff_padding.max(0.0)) as Real
}

#[allow(clippy::too_many_arguments)]
fn try_insert_clump_with_cutoff_padding(
    atoms: &mut Atom,
    registry: &AtomDataRegistry,
    body_store: &mut MultisphereBodyStore,
    def: &ClumpDef,
    com_pos: [f64; 3],
    com_vel: [f64; 3],
    density: f64,
    atom_type: u32,
    cutoff_padding: f64,
    clump_id: u32,
    first_tag: u32,
) -> Result<usize, ParticleStoreError> {
    // Compute inertia tensor (auto-detect overlap)
    let overlapping = has_overlap(&def.spheres);
    let (total_mass, tensor) = if overlapping {
        compute_inertia_tensor_montecarlo(&def.spheres, density, 100_000)
    } else {
        compute_inertia_tensor_analytical(&def.spheres, density)
    };

    let (principal_moments, principal_axes) = diagonalize_inertia(tensor);

    // Overlap volume belongs to several spheres; share the body mass by sphere volume.
    let sphere_mass = |radius: f64| density * (4.0 / 3.0) * PI * radius.powi(3);
    let mass_share = if overlapping {
        total_mass
            / def
                .spheres
                .iter()
                .map(|s| sphere_mass(s.radius))
                .sum::<f64>()
    } else {
        1.0
    };

    // Create MultisphereBody
    let mut body_offsets = Vec::with_capacity(def.spheres.len());
    let mut sub_sphere_radii = Vec::with_capacity(def.spheres.len());
    let mut sub_sphere_tags = Vec::with_capacity(def.spheres.len());

    for (si, sphere) in def.spheres.iter().enumerate() {
        let sub_tag = first_tag + si as u32;
        body_offsets.push(sphere.offset);
        sub_sphere_radii.push(sphere.radius);
        sub_sphere_tags.push(sub_tag);
    }

    let body = MultisphereBody {
        id: clump_id,
        com_pos,
        com_vel,
        quaternion: [1.0, 0.0, 0.0, 0.0],
        omega: [0.0; 3],
        angmom: [0.0; 3],
        principal_moments,
        principal_axes,
        total_mass,
        inv_mass: if total_mass > 0.0 {
            1.0 / total_mass
        } else {
            0.0
        },
        force: [0.0; 3],
        torque: [0.0; 3],
        image: [0; 3],
        body_offsets,
        sub_sphere_radii,
        sub_sphere_tags,
    };
    // Insert sub-sphere atoms first.  The body is deliberately committed only
    // after every ParticleStore row has accepted its default: an extension
    // rejection must not leave an orphan body or a partially materialized
    // clump.  Roll back already accepted rows through the facade as well.
    let original_natoms = atoms.natoms();
    let original_nlocal = atoms.nlocal();
    for (si, sphere) in def.spheres.iter().enumerate() {
        let sub_tag = first_tag + si as u32;
        let sub_pos = [
            com_pos[0] + sphere.offset[0],
            com_pos[1] + sphere.offset[1],
            com_pos[2] + sphere.offset[2],
        ];

        let sub_mass = mass_share * sphere_mass(sphere.radius);

        let global_natoms = atoms.natoms() + 1;
        if let Err(error) = ParticleStore::new(atoms, registry).push_default_local(global_natoms) {
            while atoms.nlocal() > original_nlocal {
                let last = atoms.nlocal() as usize - 1;
                ParticleStore::new(atoms, registry)
                    .swap_remove(last)
                    .expect("previously accepted clump rows must remain removable");
            }
            atoms.set_global_natoms(original_natoms);
            return Err(error);
        }
        let i = atoms.len() - 1;
        atoms.tag[i] = sub_tag;
        atoms.atom_type[i] = atom_type;
        atoms.origin_index[i] = 0;
        atoms.pos[i] = [sub_pos[0] as Real, sub_pos[1] as Real, sub_pos[2] as Real];
        atoms.vel[i] = [com_vel[0] as Real, com_vel[1] as Real, com_vel[2] as Real];
        atoms.force[i] = [0.0 as Accum; 3];
        atoms.mass[i] = sub_mass as Real;
        atoms.inv_mass[i] = 0.0 as Real;
        atoms.cutoff_radius[i] = atom_cutoff(sphere.radius, cutoff_padding);
        atoms.image[i] = [0, 0, 0];
        atoms.is_ghost[i] = false;
        let mut dem = registry.expect_mut::<DemAtom>("insert_clump");
        dem.radius[i] = sphere.radius;
        dem.density[i] = density;
        dem.inv_inertia[i] = 0.0;
        dem.quaternion[i] = [1.0, 0.0, 0.0, 0.0];
        dem.omega[i] = [0.0; 3];
        dem.ang_mom[i] = [0.0; 3];
        dem.torque[i] = [0.0; 3];
        dem.body_id[i] = clump_id as f64;
        drop(dem);
        let mut clump_data = registry.expect_mut::<ClumpAtom>("insert_clump");
        clump_data.body_id[i] = clump_id as f64;
        clump_data.body_offset[i] = sphere.offset;

        let _ = si; // suppress unused warning
    }

    let spheres = atoms.len() - def.spheres.len()..atoms.len();
    let mass = atoms.mass[spheres.clone()].iter().map(|&m| m as f64).sum();
    registry.expect_mut::<BodyMass>("insert_clump").mass[spheres].fill(mass);

    body_store.bodies.push(body);
    body_store.generate_map();
    Ok(def.spheres.len())
}

// NOTE: the contact-exclusion predicate deliberately lives in `dirt_atom`, not
// here. `insert_clump` mirrors each sub-sphere's clump id into
// `DemAtom::body_id`, so force plugins call [`dirt_atom::same_body`] and never
// need a `dirt_clump` dependency (`dirt_granular` has none). A second copy of
// the predicate over `ClumpAtom::body_id` used to exist in this crate; it had no
// callers and invited the two columns to drift apart, so it was removed. See the
// crate-level "Contact-exclusion contract" section.

/// Check if atom i is a rigid body sub-sphere.
#[inline]
pub fn is_body_atom(clump_data: &ClumpAtom, i: usize) -> bool {
    i < clump_data.body_id.len() && clump_data.body_id[i] > 0.0
}

// ── Tests ────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use dirt_atom::{DemAtom, DemAtomPlugin, Elastic, Friction, Material};
    use dirt_test_utils::{ParticleFixture, ParticleSpec};
    use soil_core::{
        Atom, AtomData, AtomDataRegistry, BoundaryType, ParticleStoreError, SingleProcessComm,
    };

    /// A deliberately malformed extension used to prove that clump construction
    /// never commits its body resource before all particle rows are accepted.
    #[derive(Default)]
    struct RejectDefaultRow;

    impl AtomData for RejectDefaultRow {
        fn as_any(&self) -> &dyn std::any::Any {
            self
        }
        fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
            self
        }
        fn snapshot(&self) -> Box<dyn AtomData> {
            Box::new(Self)
        }
        fn len(&self) -> usize {
            0
        }
        unsafe fn push_default(&mut self) {}
        unsafe fn truncate(&mut self, _: usize) {}
        unsafe fn swap_remove(&mut self, _: usize) {}
        fn pack(&self, _: usize, _: &mut Vec<f64>) {}
        unsafe fn unpack(&mut self, _: &[f64]) -> usize {
            0
        }
        unsafe fn apply_permutation(&mut self, _: &[usize], _: usize) {}
    }

    /// Non-overlapping dimer (center distance > r1 + r2) for deterministic tests.
    fn make_dimer_def() -> ClumpDef {
        ClumpDef {
            name: "dimer".to_string(),
            spheres: vec![
                ClumpSphereConfig {
                    offset: [-0.0015, 0.0, 0.0],
                    radius: 0.001,
                },
                ClumpSphereConfig {
                    offset: [0.0015, 0.0, 0.0],
                    radius: 0.001,
                },
            ],
        }
    }

    fn setup_clump_test() -> (Atom, AtomDataRegistry, MultisphereBodyStore) {
        let atoms = Atom::new();
        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
        registry
            .register_for_atoms(ClumpAtom::new(), &atoms)
            .unwrap();
        registry
            .register_for_atoms(BodyMass::default(), &atoms)
            .unwrap();
        (atoms, registry, MultisphereBodyStore::new())
    }

    /// Loads a checkpoint without body data over the setup state of one dimer.
    fn load_checkpoint_without_bodies(body_ids: [f64; 2]) -> App {
        let (mut atoms, registry, mut store) = setup_clump_test();
        let def = make_dimer_def();
        insert_clump(
            &mut atoms, &registry, &mut store, &def, [0.0; 3], [0.0; 3], 2500.0, 0, 1,
        );
        {
            let mut clump = registry.expect_mut::<ClumpAtom>("test");
            // SAFETY: two rows replace two rows, and the test reads no other extension.
            unsafe {
                clump.truncate(0);
                for id in body_ids {
                    assert_eq!(clump.unpack(&[id, 0.0, 0.0, 0.0]), 4);
                }
            }
        }
        let mut app = App::new();
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(store);
        app.add_setup_system(restore_bodies, ScheduleSetupSet::PostSetup);
        app.prepare();
        app
    }

    #[test]
    fn a_clump_as_long_as_the_box_may_touch_its_image() {
        let mut checked = 0;
        for (n, low) in [0.0, -0.015, 0.3, -7.0, 1000.0, 0.1234567]
            .into_iter()
            .enumerate()
        {
            for k in 1..200 {
                // A dimer with offsets and radius of six decimals, as in a configuration file.
                let offset = f64::from(k * 70 + n as i32) * 1.0e-6;
                let radius = f64::from(k * 30 + 1) * 1.0e-6;
                let sphere = |x: f64| ClumpSphereConfig {
                    offset: [x, 0.0, 0.0],
                    radius,
                };
                let def = ClumpDef {
                    name: "dimer".to_string(),
                    spheres: vec![sphere(-offset), sphere(offset)],
                };
                let length = 2.0 * (offset + radius);
                let refused = |length: f64, random: bool| {
                    let mut domain = Domain::new();
                    domain.boundaries_low = [low; 3];
                    domain.boundaries_high = [low + length, low + 1.0, low + 1.0];
                    domain.update_derived();
                    overlaps_own_image(&def, random, &domain)
                };
                for random in [false, true] {
                    assert!(!refused(length, random), "{low} {offset} {radius}");
                    assert!(refused(length * (1.0 - 1.0e-6), random), "{low} {offset}");
                    checked += 1;
                }
            }
        }
        assert_eq!(checked, 6 * 199 * 2);
    }

    #[test]
    #[should_panic(expected = "no rigid-body data for 1 of its clumps")]
    fn a_checkpoint_of_clumps_without_their_bodies_is_refused() {
        load_checkpoint_without_bodies([1.0, 1.0]);
    }

    #[test]
    fn a_checkpoint_without_clumps_needs_no_bodies() {
        let app = load_checkpoint_without_bodies([0.0, 0.0]);
        let store = app.get_resource_ref::<MultisphereBodyStore>().unwrap();
        assert!(store.bodies.is_empty(), "the inserted clump is not kept");
    }

    #[test]
    fn fixture_registers_clump_extension_with_matching_rows() {
        let mut fixture = ParticleFixture::single(ParticleSpec::new(7, [0.0; 3], 0.001)).build();
        let mut clump = ClumpAtom::new();
        clump.body_id.push(3.0);
        clump.body_offset.push([0.0; 3]);
        fixture.register_atom_data(clump);
        let clump = fixture.registry.expect::<ClumpAtom>("fixture clump");
        assert!(is_body_atom(&clump, 0));
    }

    /// Error of `ClumpPlugin` for an insertion with the extra `line`.
    fn insert_error(line: &str) -> Option<String> {
        let mut app = App::new();
        app.add_resource(Config::from_str(&format!(
            r#"
[[dem.materials]]
name = "glass"
youngs_mod = 8.7e9
poisson_ratio = 0.3
restitution = 0.9
friction = 0.5

[[clump.definitions]]
name = "dimer"
spheres = [{{ offset = [0.0, 0.0, 0.0], radius = 0.001 }}]

[[clump.insert]]
definition = "dimer"
count = 1
density = 2500.0
material = "glass"
{line}
"#
        )));
        app.try_add_plugins(DemAtomPlugin)
            .expect("valid material setup must satisfy ClumpPlugin dependency");
        let result = app.try_add_plugins(ClumpPlugin);
        result.err().map(|error| error.to_string())
    }

    #[test]
    fn degenerate_clump_region_is_a_typed_plugin_error() {
        let region = "region = { type = \"block\", min = [1.0, 1.0, 1.0], max = [1.0, 2.0, 2.0] }";
        let error = insert_error(region).expect("the region is empty");
        assert!(error.contains("min[0] must be less than max[0]"), "{error}");
    }

    #[test]
    fn invalid_clump_velocity_is_a_typed_plugin_error() {
        for value in ["-0.1", "nan", "inf"] {
            let error = insert_error(&format!("velocity = {value}"));
            let error = error.unwrap_or_else(|| panic!("velocity = {value} is accepted"));
            assert!(error.contains("finite and non-negative"), "{error}");
        }
        assert_eq!(insert_error("velocity = 0.0"), None);
    }

    #[test]
    fn zero_clump_velocity_is_the_same_as_none() {
        let at_rest = inserted_state(Some(3), None, 0.03);
        assert_eq!(inserted_state(Some(3), Some(0.0), 0.03), at_rest);
    }

    #[test]
    #[should_panic(expected = "the box is too small for clump 'dimer' on axis 0")]
    fn a_box_that_leaves_no_room_for_a_clump_is_refused() {
        // The half width equals the bounding radius, so the default region has no width.
        inserted_state(None, None, 0.0025);
    }

    fn clump_state_bits(atoms: &Atom, bodies: &MultisphereBodyStore) -> Vec<u64> {
        let mut bits = Vec::new();
        for pos in atoms.pos.iter() {
            bits.extend(pos.iter().map(|x| (*x as f64).to_bits()));
        }
        for vel in atoms.vel.iter() {
            bits.extend(vel.iter().map(|x| (*x as f64).to_bits()));
        }
        for body in &bodies.bodies {
            bits.extend(body.com_pos.iter().map(|x| x.to_bits()));
            bits.extend(body.com_vel.iter().map(|x| x.to_bits()));
            for sphere_offset in &body.body_offsets {
                bits.extend(sphere_offset.iter().map(|x| x.to_bits()));
            }
        }
        bits
    }

    fn seeded_insert_snapshot(seed: Option<u64>) -> Vec<u64> {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();
        let insert = ClumpInsertConfig {
            definition: "dimer".to_string(),
            count: 6,
            density: 2500.0,
            material: "glass".to_string(),
            velocity: Some(0.25),
            region: Some(Region::Block {
                min: [-0.02, -0.02, -0.02],
                max: [0.02, 0.02, 0.02],
            }),
            random_orientation: true,
            seed,
        };
        let eff_radius = def
            .spheres
            .iter()
            .map(|s| {
                let d = (s.offset[0].powi(2) + s.offset[1].powi(2) + s.offset[2].powi(2)).sqrt();
                d + s.radius
            })
            .fold(0.0_f64, f64::max);
        let region = insert.region.clone().expect("test region");
        let mut rng = clump_insert_rng(&insert);
        let comm = CommResource(Box::new(SingleProcessComm::new()));
        let mut placed = Inserted::gather(&comm, &atoms, &bodies);

        let (inserted, _) = insert_clumps_with_rng(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            &insert,
            0,
            0.0,
            eff_radius,
            &region,
            &mut placed,
            &Domain::new(),
            |_| true,
            &mut rng,
        );

        assert_eq!(inserted, insert.count);
        clump_state_bits(&atoms, &bodies)
    }

    fn config_insert_snapshot(seed: Option<u64>) -> Vec<u64> {
        inserted_state(seed, Some(0.25), 0.03)
    }

    /// State after inserting six dimers in a cube of half width `half`.
    fn inserted_state(seed: Option<u64>, velocity: Option<f64>, half: f64) -> Vec<u64> {
        let mut app = App::new();
        let atoms = Atom::new();
        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
        registry
            .register_for_atoms(ClumpAtom::new(), &atoms)
            .unwrap();
        registry
            .register_for_atoms(BodyMass::default(), &atoms)
            .unwrap();

        let mut domain = Domain::new();
        domain.boundaries_low = [-half; 3];
        domain.boundaries_high = [half; 3];
        domain.sub_domain_low = domain.boundaries_low;
        domain.sub_domain_high = domain.boundaries_high;
        domain.size = [2.0 * half; 3];
        domain.sub_length = domain.size;
        domain.volume = (2.0 * half).powi(3);

        let mut clump_registry = ClumpRegistry::new();
        clump_registry.defs.push(make_dimer_def());

        let insert = ClumpInsertConfig {
            definition: "dimer".to_string(),
            count: 6,
            density: 2500.0,
            material: "glass".to_string(),
            velocity,
            region: (half > 0.02).then_some(Region::Block {
                min: [-0.02, -0.02, -0.02],
                max: [0.02, 0.02, 0.02],
            }),
            random_orientation: true,
            seed,
        };

        let mut materials = dirt_atom::MaterialTable::new();
        materials
            .add(
                Material::new("glass", Elastic::new(8.7e9, 0.3, 0.9)).with_friction(Friction {
                    sliding: 0.5,
                    ..Friction::default()
                }),
            )
            .unwrap();
        materials.build_pair_tables();

        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(domain);
        app.add_resource(clump_registry);
        app.add_resource(MultisphereBodyStore::new());
        app.add_resource(ClumpTopConfig {
            definitions: None,
            insert: Some(vec![insert]),
        });
        app.add_resource(materials);
        app.add_resource(SchedulerManager::default());
        app.add_setup_system(
            clump_insert_atoms.label(CLUMP_INSERT),
            ScheduleSetupSet::Setup,
        );
        app.organize_systems();
        app.setup();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();
        clump_state_bits(&atoms, &bodies)
    }

    #[test]
    fn test_quat_rotate_identity() {
        let q = [1.0, 0.0, 0.0, 0.0];
        let v = [1.0, 2.0, 3.0];
        let result = quat_rotate(q, v);
        assert!((result[0] - 1.0).abs() < 1e-12);
        assert!((result[1] - 2.0).abs() < 1e-12);
        assert!((result[2] - 3.0).abs() < 1e-12);
    }

    #[test]
    fn test_quat_rotate_90_degrees_z() {
        let angle = std::f64::consts::FRAC_PI_2;
        let half = angle * 0.5;
        let q = [half.cos(), 0.0, 0.0, half.sin()];
        let v = [1.0, 0.0, 0.0];
        let result = quat_rotate(q, v);
        assert!((result[0]).abs() < 1e-12);
        assert!((result[1] - 1.0).abs() < 1e-12);
        assert!((result[2]).abs() < 1e-12);
    }

    #[test]
    fn test_compute_clump_inertia_single_sphere() {
        let spheres = vec![ClumpSphereConfig {
            offset: [0.0, 0.0, 0.0],
            radius: 0.001,
        }];
        let density = 2500.0;
        let (mass, inertia) = compute_clump_inertia(&spheres, density);

        let expected_mass = density * (4.0 / 3.0) * PI * 0.001_f64.powi(3);
        let expected_inertia = 0.4 * expected_mass * 0.001 * 0.001;

        assert!((mass - expected_mass).abs() < 1e-15);
        assert!(
            (inertia - expected_inertia).abs() / expected_inertia < 1e-12,
            "got {}, expected {}",
            inertia,
            expected_inertia
        );
    }

    #[test]
    fn test_insert_clump_creates_correct_atoms() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        let count = insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );

        assert_eq!(count, 2, "Should insert 2 sub-spheres (no parent atom)");
        assert_eq!(atoms.nlocal(), 2);
        assert_eq!(atoms.natoms(), 2);
        assert_eq!(bodies.bodies.len(), 1);

        // Both atoms are sub-spheres with real radii
        let dem = registry.expect::<DemAtom>("test_insert_clump_creates_correct_atoms");
        assert!((dem.radius[0] - 0.001).abs() < 1e-10);
        assert!((dem.radius[1] - 0.001).abs() < 1e-10);

        // Sub-sphere positions offset from COM
        assert!((atoms.pos[0][0] - (-0.0015)).abs() < 1e-10);
        assert!((atoms.pos[1][0] - 0.0015).abs() < 1e-10);

        // Sub-spheres have zero inv_mass
        assert_eq!(atoms.inv_mass[0], 0.0);
        assert_eq!(atoms.inv_mass[1], 0.0);

        // Body has correct mass
        let r = 0.001;
        let m_sphere = 2500.0 * (4.0 / 3.0) * PI * r * r * r;
        assert!(
            (bodies.bodies[0].total_mass - 2.0 * m_sphere).abs() / (2.0 * m_sphere) < 1e-12,
            "mass: got {}, expected {}",
            bodies.bodies[0].total_mass,
            2.0 * m_sphere
        );

        // Body has principal moments (diagonalized)
        assert!(bodies.bodies[0].principal_moments[0] > 0.0);
    }

    #[test]
    fn clump_row_rejection_rolls_back_atoms_before_body_commit() {
        let mut atoms = Atom::new();
        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
        registry
            .register_for_atoms(ClumpAtom::new(), &atoms)
            .unwrap();
        registry
            .register_for_atoms(RejectDefaultRow, &atoms)
            .unwrap();
        let mut bodies = MultisphereBodyStore::new();
        let error = try_insert_clump_with_cutoff_padding(
            &mut atoms,
            &registry,
            &mut bodies,
            &make_dimer_def(),
            [0.0; 3],
            [0.0; 3],
            2500.0,
            0,
            0.0,
            7,
            1,
        )
        .unwrap_err();
        assert_eq!(error, ParticleStoreError::MalformedExtensionRecord);
        assert!(atoms.is_empty());
        assert_eq!((atoms.nlocal(), atoms.nghost(), atoms.natoms()), (0, 0, 0));
        assert!(registry.validate_rows(0));
        assert!(bodies.bodies.is_empty());
        assert_eq!(bodies.find_by_id(7), None);
    }

    #[test]
    fn test_seeded_clump_insertion_is_byte_stable() {
        let first = seeded_insert_snapshot(Some(20260705));
        let second = seeded_insert_snapshot(Some(20260705));
        assert_eq!(
            first, second,
            "same [[clump.insert]] seed must reproduce positions, velocities, and orientations"
        );

        let different_seed = seeded_insert_snapshot(Some(20260706));
        assert_ne!(
            first, different_seed,
            "changing [[clump.insert]] seed should change the insertion stream"
        );

        let default_a = seeded_insert_snapshot(None);
        let default_b = seeded_insert_snapshot(None);
        assert_eq!(
            default_a, default_b,
            "omitting [[clump.insert]] seed should still use the deterministic default"
        );
    }

    #[test]
    fn test_config_clump_insert_system_is_byte_stable() {
        let first = config_insert_snapshot(Some(20260705));
        let second = config_insert_snapshot(Some(20260705));
        assert_eq!(
            first, second,
            "the clump_insert_atoms setup system must honor [[clump.insert]] seed"
        );

        let different_seed = config_insert_snapshot(Some(20260706));
        assert_ne!(
            first, different_seed,
            "changing [[clump.insert]] seed should change the config insertion stream"
        );

        let default_a = config_insert_snapshot(None);
        let default_b = config_insert_snapshot(None);
        assert_eq!(
            default_a, default_b,
            "the clump_insert_atoms setup system must use the deterministic default seed"
        );
    }

    #[test]
    fn test_same_body_exclusion() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );

        // Atoms 0 and 1 are in the same body. The predicate the contact kernels
        // actually call reads `DemAtom::body_id`, so assert on that mirror.
        assert!(dirt_atom::same_body(
            &registry.expect::<DemAtom>("test_same_body_exclusion"),
            0,
            1
        ));
        // The ClumpAtom column this crate integrates from must agree with it.
        let clump = registry.expect::<ClumpAtom>("test_same_body_exclusion");
        assert_eq!(clump.body_id[0], clump.body_id[1]);
        assert!(clump.body_id[0] > 0.0);
    }

    #[test]
    fn test_different_bodies_not_excluded() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );
        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.01, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            2,
        );

        // Sub-spheres from different bodies not excluded
        let dem = registry.expect::<DemAtom>("test_different_bodies_not_excluded");
        assert!(!dirt_atom::same_body(&dem, 0, 2)); // body 1 sub vs body 2 sub
        assert!(!dirt_atom::same_body(&dem, 1, 3));
    }

    #[test]
    fn test_force_aggregation() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );

        // Apply force to sub-sphere 0 (at x = -0.0015)
        atoms.force[0] = [0.0, 0.0, 10.0];

        let mut app = App::new();
        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(bodies);
        app.add_update_system(aggregate_clump_forces, ParticleSimScheduleSet::PostForce);
        app.organize_systems();
        app.run();

        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();

        // Force transferred to body
        assert!(
            (bodies.bodies[0].force[2] - 10.0).abs() < 1e-10,
            "Body z-force should be 10.0, got {}",
            bodies.bodies[0].force[2]
        );

        // Sub-sphere force zeroed
        assert!(
            atoms.force[0][2].abs() < 1e-10,
            "Sub-sphere force should be zeroed"
        );

        // Torque: r × F where r = q * offset = [-0.0015, 0, 0] (identity q)
        // [-0.0015, 0, 0] × [0, 0, 10] = [0, 0.015, 0]
        assert!(
            (bodies.bodies[0].torque[1] - 0.015).abs() < 1e-10,
            "Body y-torque should be 0.015, got {}",
            bodies.bodies[0].torque[1]
        );
    }

    #[test]
    fn test_position_update_after_rotation() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );

        // Rotate body 90° about z-axis
        let angle = std::f64::consts::FRAC_PI_2;
        let half = angle * 0.5;
        bodies.bodies[0].quaternion = [half.cos(), 0.0, 0.0, half.sin()];

        let mut app = App::new();
        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(bodies);
        app.add_update_system(
            update_clump_positions,
            ParticleSimScheduleSet::PostFinalIntegration,
        );
        app.organize_systems();
        app.run();

        let atoms = app.get_resource_ref::<Atom>().unwrap();

        // After 90° z rotation:
        // Sub 0 offset [-0.0015, 0, 0] -> [0, -0.0015, 0]
        assert!((atoms.pos[0][0]).abs() < 1e-10);
        assert!((atoms.pos[0][1] - (-0.0015)).abs() < 1e-10);

        // Sub 1 offset [0.0015, 0, 0] -> [0, 0.0015, 0]
        assert!((atoms.pos[1][0]).abs() < 1e-10);
        assert!((atoms.pos[1][1] - 0.0015).abs() < 1e-10);
    }

    #[test]
    fn test_dimer_free_fall() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        let com_pos = [0.0, 0.0, 0.1];
        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            com_pos,
            [0.0; 3],
            2500.0,
            0,
            1,
        );
        atoms.dt = 1e-6;

        let gravity_z = -9.81;
        let total_mass = bodies.bodies[0].total_mass;

        let nsteps = 100;
        let dt = atoms.dt;
        let mut expected_vel_z = 0.0;
        let mut expected_pos_z = com_pos[2];

        for _ in 0..nsteps {
            // Apply gravity to body
            bodies.bodies[0].force = [0.0, 0.0, total_mass * gravity_z];

            // Initial half-step
            body::integrate_body_initial(&mut bodies.bodies[0], dt);

            // Expected trajectory
            expected_vel_z += 0.5 * dt * gravity_z;
            expected_pos_z += expected_vel_z * dt;

            // Final half-step (same force)
            bodies.bodies[0].force = [0.0, 0.0, total_mass * gravity_z];
            body::integrate_body_final(&mut bodies.bodies[0], dt);
            expected_vel_z += 0.5 * dt * gravity_z;
        }

        assert!(
            (bodies.bodies[0].com_pos[2] - expected_pos_z).abs() < 1e-14,
            "COM z: got {}, expected {}",
            bodies.bodies[0].com_pos[2],
            expected_pos_z
        );
    }

    #[test]
    fn test_subsphere_velocity_from_rotation() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            2500.0,
            0,
            1,
        );

        bodies.bodies[0].omega = [0.0, 0.0, 100.0];

        let mut app = App::new();
        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(bodies);
        app.add_update_system(
            update_clump_positions,
            ParticleSimScheduleSet::PostFinalIntegration,
        );
        app.organize_systems();
        app.run();

        let atoms = app.get_resource_ref::<Atom>().unwrap();

        // Sub 1 at offset [0.0015, 0, 0]:
        // vel = [1,0,0] + [0,0,100]×[0.0015,0,0] = [1, 0.15, 0]
        assert!((atoms.vel[1][0] - 1.0).abs() < 1e-10);
        assert!((atoms.vel[1][1] - 0.15).abs() < 1e-10);
    }

    #[test]
    fn test_contact_on_one_sphere_creates_torque() {
        let (mut atoms, registry, mut bodies) = setup_clump_test();
        let def = make_dimer_def();

        insert_clump(
            &mut atoms,
            &registry,
            &mut bodies,
            &def,
            [0.0, 0.0, 0.0],
            [0.0; 3],
            2500.0,
            0,
            1,
        );

        // Force in y on right sub-sphere (at x = +0.0015)
        atoms.force[1] = [0.0, 5.0, 0.0];

        let mut app = App::new();
        app.add_resource(atoms);
        app.add_resource(registry);
        app.add_resource(bodies);
        app.add_update_system(aggregate_clump_forces, ParticleSimScheduleSet::PostForce);
        app.organize_systems();
        app.run();

        let bodies = app.get_resource_ref::<MultisphereBodyStore>().unwrap();

        // Force on body
        assert!((bodies.bodies[0].force[1] - 5.0).abs() < 1e-10);

        // Torque: [0.0015, 0, 0] × [0, 5, 0] = [0, 0, 0.0075]
        assert!(
            (bodies.bodies[0].torque[2] - 0.0075).abs() < 1e-10,
            "z-torque should be 0.0075, got {}",
            bodies.bodies[0].torque[2]
        );
    }

    /// The subdomains of 2 x 3 x 2 ranks with borders at uneven fractions of the box.
    fn rank_domains(low: [f64; 3], tilt: [f64; 3], periodic: [bool; 3]) -> Vec<Domain> {
        let cuts = [
            &[0.0, 0.45, 1.0][..],
            &[0.0, 0.3, 0.7, 1.0],
            &[0.0, 0.6, 1.0],
        ];
        let size = [1.0, 2.0, 0.5];
        let mut domains = Vec::new();
        for rank in 0..12 {
            let place = [rank / 6, rank / 2 % 3, rank % 2];
            let mut domain = Domain::new();
            domain.triclinic = tilt != [0.0; 3];
            domain.tilt = tilt;
            for d in 0..3 {
                let [lower, upper] = [0, 1].map(|end| cuts[d][place[d] + end]);
                domain.boundaries_low[d] = low[d];
                domain.boundaries_high[d] = low[d] + size[d];
                domain.sub_domain_low[d] = low[d] + lower * size[d];
                domain.sub_domain_high[d] = low[d] + upper * size[d];
                domain.sub_lamda_low[d] = lower;
                domain.sub_lamda_high[d] = upper;
                if !periodic[d] {
                    domain.boundary_type[d] = BoundaryType::Fixed;
                }
            }
            domain.update_derived();
            domains.push(domain);
        }
        domains
    }

    /// Also outside the tilted cell, at its faces and borders, and beyond faces that are fixed.
    #[test]
    fn every_clump_position_has_one_owner() {
        let steps = [-1.3, -1e-9, -1e-17, 0.0, 1e-17, 1e-9, 0.2];
        let near = |ends: &'static [f64]| {
            ends.iter()
                .flat_map(move |end| steps.map(|step| end + step))
        };
        let xs = || near(&[0.0, 0.45, 1.0]);
        let ys = || near(&[0.0, 0.3, 0.7, 1.0]);
        let zs = || near(&[0.0, 0.6, 1.0]);
        for tilt in [[0.0; 3], [0.45, 0.0, 0.0], [0.45, -0.3, 0.8]] {
            for low in [[0.0; 3], [-0.7, 0.3, 1e5]] {
                for fixed in [None, Some(0), Some(1), Some(2)] {
                    let domains = rank_domains(low, tilt, [0, 1, 2].map(|d| Some(d) != fixed));
                    let owners = |com| domains.iter().filter(|d| owns_clump(d, com)).count();
                    let cell = rank_domains(low, tilt, [true; 3]).remove(0);
                    for (x, y) in xs().flat_map(|x| ys().map(move |y| (x, y))) {
                        for z in zs() {
                            // Next to the faces of the cell, and next to those of the box.
                            let plain = [x, y, z];
                            let plain = [0, 1, 2].map(|d| low[d] + plain[d] * cell.size[d]);
                            for com in [cell.lamda2x([x, y, z]), plain] {
                                let count = owners(com);
                                assert_eq!(count, 1, "{tilt:?} {low:?} {fixed:?} {com:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A clump in the cell belongs to the rank that owns its position, and so do its images.
    #[test]
    fn periodic_images_of_a_clump_in_a_tilted_box_have_the_same_owner() {
        let domains = rank_domains([0.1, -0.2, 0.3], [0.45, -0.3, 0.8], [true; 3]);
        let steps = || (0..9).map(|k| (f64::from(k) + 0.5) / 9.0);
        for (x, y) in steps().flat_map(|x| steps().map(move |y| (x, y))) {
            for z in steps() {
                let com = domains[0].lamda2x([x, y, z]);
                let owner = domains.iter().position(|domain| domain.owns(com));
                for shift in [
                    [0.0; 3],
                    [1.0, 0.0, 0.0],
                    [0.0, -1.0, 0.0],
                    [-2.0, 1.0, 3.0],
                ] {
                    let image = domains[0].lamda2x([x + shift[0], y + shift[1], z + shift[2]]);
                    let found = domains.iter().position(|domain| owns_clump(domain, image));
                    assert_eq!((found, found.is_some()), (owner, true), "{com:?} {shift:?}");
                }
            }
        }
    }
}
