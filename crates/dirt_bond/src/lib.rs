//! Bonded Particle Model (BPM) forces for DEM simulations.
//!
//! This crate provides [`DemBondPlugin`], which adds elastic bond forces
//! between particle pairs using a beam-theory (cylindrical bond) model.
//! Each bond resists four independent deformation channels:
//!
//! ## Deformation channels
//!
//! | Channel                   | Stiffness (beam form) | Physical meaning                             |
//! |---------------------------|-----------------------|----------------------------------------------|
//! | Normal (extension/compression) | `K_n   = E · A / L`   | stretching/compressing the bond along **n̂** |
//! | Shear                     | `K_t   = G · A / L`   | sliding perpendicular to **n̂**              |
//! | Twist (torsion)           | `K_tor = G · J / L`   | rotating about **n̂**                        |
//! | Bending                   | `K_bend = E · I / L`  | relative rotation perpendicular to **n̂**    |
//!
//! where for a solid cylindrical bond of radius `r_b`:
//! `A = π r_b²`, `J = ½ π r_b⁴` (polar second moment), and
//! `I = ¼ π r_b⁴ = ½ J` (second moment for bending).
//! `L = r₀` is the equilibrium bond length.
//!
//! ## Force and moment equations
//!
//! **Normal force** along unit bond axis **n̂** (from *i* to *j*):
//!
//! ```text
//! F_n = (K_n · δ  +  γ_n · v_n) · n̂,     δ = |r_ij| − r₀
//! ```
//!
//! **Shear force** (history-dependent, Δs turned with the bond and kept ⊥ to n̂):
//!
//! ```text
//! F_t  = K_t · Δs  +  γ_t · v_t
//! ```
//!
//! applied as **+F_t on atom i (lower tag) and −F_t on atom j** — so when the
//! higher-tag atom slides below the lower-tag atom (v_t · ẑ < 0), the lower-tag
//! atom is pulled downward and the higher-tag atom is pulled back up,
//! damping the relative transverse motion. Shear is evaluated at the
//! bond mid-point; the resulting force produces a lever-arm torque on both
//! particles (`τ_shear = (L/2) n̂ × F_t`).
//!
//! **Twist moment** (along n̂, Δθ component along n̂):
//!
//! ```text
//! M_tor  = K_tor · (Δθ · n̂) n̂  +  γ_tor · (ω_rel · n̂) n̂
//! ```
//!
//! **Bending moment** (⊥ to n̂, Δθ with n̂ component removed):
//!
//! ```text
//! M_bend = K_bend · (Δθ − (Δθ · n̂) n̂)  +  γ_bend · (ω_rel − (ω_rel · n̂) n̂)
//! ```
//!
//! Δs, Δθ, and the plastic-bending anchor are stored in the lab frame and turned with
//! the bond each step: by the rotation of n̂, then by the pair's mean spin about n̂.
//!
//! Both moments applied as **+M on atom i, −M on atom j**, which damps
//! relative rotation (matches LIGGGHTS/Fortran BPM convention).
//!
//! ## Damping
//!
//! Per-channel viscous damping is derived from a **critical-damping ratio** `β ∈ [0, 1]`:
//!
//! ```text
//! γ   = 2 β √( m* · K_eff )      for F_n, F_t
//! γ_M = 2 β √( I* · K_eff )      for M_tor, M_bend
//! ```
//!
//! using the reduced mass `m* = m_i m_j / (m_i + m_j)` and reduced MOI
//! `I* = I_i I_j / (I_i + I_j)` of the bonded pair. Each channel accepts an
//! optional raw-`γ` override that bypasses the β-based calculation.
//!
//! ## Breakage (beam-stress criterion)
//!
//! A bond breaks when either combined stress at the extreme fibre exceeds its limit:
//!
//! ```text
//! σ = F_n / A  +  2 |M_bend| r_b / J     →  break if σ > σ_max   (tensile)
//! τ = |F_t| / A  +  |M_tor| r_b / J      →  break if τ > τ_max   (shear)
//! ```
//!
//! ## When a bond ends
//!
//! A bond ends on all ranks in the same step, and contact between the two particles resumes.
//! It ends when the criterion trips, when [`BondRemovals`] requests it, or when one of its
//! particles leaves the simulation. `bonds_broken` counts the first two, over all ranks.
//!
//! ## Bond geometry
//!
//! The bond radius for each pair is `r_b = bond_radius_ratio · min(R_i, R_j)`.
//! Setting `bond_radius_ratio = 1.0` gives bonds as wide as the smaller particle.
//!
//! ## Configuration mode
//!
//! You can parametrise stiffness two ways:
//!
//! - **Material mode:** give `youngs_modulus` *E* and `shear_modulus` *G*;
//!   stiffnesses are derived per-bond from beam theory. This is the paper-standard mode.
//! - **Direct mode:** give `normal_stiffness`, `shear_stiffness`, `twist_stiffness`,
//!   `bending_stiffness` directly (units N/m or N·m/rad). Used when E/G are not set.
//!
//! If both are set, material-mode wins for whichever channels E/G apply to.
//!
//! ## TOML example
//!
//! ```toml
//! [bonds]
//! auto_bond = true
//! bond_tolerance = 1.001
//! bond_radius_ratio = 1.0
//!
//! # Material mode
//! youngs_modulus = 1.0e9      # E (Pa)
//! shear_modulus  = 4.0e8      # G (Pa)
//!
//! # Damping ratios (critical = 1.0)
//! beta_normal  = 0.05
//! beta_shear   = 0.05
//! beta_twist   = 0.05
//! beta_bending = 0.05
//!
//! # Breakage (combined-stress with Weibull tensile threshold):
//! seed = 0                    # Weibull-sampler RNG seed
//! [bonds.breakage]
//! kind    = "combined_stress"
//! tensile = { kind = "weibull", mean = 5.0e7, m = 8.0, l_calib = 0.020 }
//! shear   = { kind = "constant", value = 3.0e7 }
//!
//! # Plasticity — bending and axial channels independently configurable.
//! # Bending: Guo 2018 elastic-perfectly-plastic at M^p = (4/3) σ_0 r_b³.
//! [bonds.plasticity.bending]
//! kind         = "guo_bending"
//! yield_stress = 1.23e8
//!
//! # Axial: piecewise-linear hardening — slope K_e until 1% strain, then
//! # K_e/2 until 2%, then K_e/10 until 3%, then flat (perfectly plastic).
//! [bonds.plasticity.axial]
//! kind                = "piecewise"
//! breakpoint_strains  = [0.01, 0.02, 0.03]
//! slope_multipliers   = [0.5, 0.1, 0.0]
//! ```
//!
//! ## Neighbor list
//!
//! Bonds need `newton = true` in `[neighbor]`, the default. A run that has bonds and
//! `newton = false` stops during setup.
//!
//! ## Restart
//!
//! With `[restart] read = true`, the checkpoint decides which bonds exist:
//!
//! | Checkpoint | `auto_bond` and `file` |
//! |---|---|
//! | holds bonds | ignored; exactly those bonds are kept |
//! | holds none, and bonds were never configured before it | create the bonds, once |
//! | holds none, but bonds were configured before it | ignored; broken bonds stay broken |
//! | holds none, and is too old to record whether bonds were asked for | ignored |
//!
//! Broken bonds stay broken, and contact between their particles stays active. A bond that
//! only one of its particles holds, as older versions could write, is removed.
//!
//! All ranks take the same decision. Rank 0 prints a line whenever `auto_bond` or
//! `file` is ignored. Add [`DemBondPlugin`] after the plugin that loads the checkpoint
//! (`PrintPlugin`, part of `CorePlugins`); a restart in the other order is an error.
//!
//! ## Usage
//!
//! This crate exports [`DemBondPlugin`]. It does **not** depend on `dirt_core`;
//! a full application is assembled through the `dirt_core` umbrella, whose
//! prelude re-exports `DemBondPlugin` next to the core and granular plugin
//! groups:
//!
//! ```text
//! // (built from the dirt_core umbrella crate, not from dirt_bond itself —
//! //  this crate has no dirt_core dependency, so the snippet is illustrative)
//! use dirt_core::prelude::*; // re-exports DemBondPlugin, CorePlugins, GranularDefaultPlugins
//!
//! let mut app = App::new();
//! app.add_plugins(CorePlugins)
//!     .add_plugins(GranularDefaultPlugins) // Hertz-Mindlin contact + Verlet
//!     .add_plugins(DemBondPlugin);         // bond forces; contact suppressed on bonded pairs
//! app.start();
//! ```
//!
//! If you depend on this crate directly, import the plugin from here
//! (`use dirt_bond::DemBondPlugin;`) and supply your own core/granular plugins.
//! `DemBondPlugin` needs the granular contact plugin present so non-bonded
//! pairs still interact; contact on bonded pairs is suppressed via
//! `soil_core`'s `BondStore`.
//!
//! ## Thermo output
//!
//! [`BondMetrics`] publishes three keys each thermo step:
//!
//! - `bond_strain` — mean axial strain `δ/r₀` over all live bonds (0 if none).
//! - `bonds_broken` — cumulative bonds broken since the run started.
//! - `bond_missing` — bonds skipped this step because the partner atom was not
//!   visible (ghost cutoff too small, or an MPI cut runs through a bond).

// Public API documentation-completeness gate: every public item in this crate
// must carry a doc comment. Enforced on both `cargo build` (rustc) and
// `cargo doc` (rustdoc; e.g. `RUSTDOCFLAGS="-D missing_docs"`). Document real
// API intent here — do not add empty doc comments just to satisfy the lint.
#![deny(missing_docs)]

use std::any::Any;
use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;
use std::fs::File;
use std::io::{BufRead, BufReader};

use grass_app::prelude::*;
use grass_scheduler::prelude::*;
use serde::Deserialize;

use dirt_atom::{spring_timestep, DemAtom, TimestepLimits};
use dirt_schedule::{
    AUTO_BOND, BOND_BREAKAGE_INIT, BOND_FORCE, BOND_GHOST_CUTOFF, BOND_PLASTICITY_INIT, LOAD_BONDS,
};
use soil_core::{
    Atom, AtomData, BondEntry, BondStore, CommResource, Config, Domain, Neighbor, Optional,
    ParticleSimScheduleSet, ParticlesWith, Read, ScheduleSetupSet, VirialStress,
    VirialStressPlugin, Write, NEIGHBOR_SETUP,
};
use soil_print::{RestartConfig, Thermo};

pub mod breakage;
pub mod plasticity;
use breakage::{BreakageConfig, BreakageCriterion, Unbreakable};
use plasticity::{BondPlasticityModel, PlasticityConfig};

// ── BondConfig ──────────────────────────────────────────────────────────────

/// Deserialized TOML `[bonds]` configuration section.
///
/// See the [module-level docs](crate) for the full parameter reference.
#[derive(Deserialize, Clone)]
#[serde(deny_unknown_fields)]
pub struct BondConfig {
    /// When `true`, automatically bond all particle pairs whose centre-to-centre
    /// distance is within `bond_tolerance × (R_i + R_j)` during setup. On a restart,
    /// see [Restart](crate#restart).
    #[serde(default)]
    pub auto_bond: bool,
    /// Multiplier on sum-of-radii for auto-bond eligibility. Default: `1.001`.
    #[serde(default = "default_bond_tolerance")]
    pub bond_tolerance: f64,
    /// Bond radius as a multiple of `min(R_i, R_j)`. Default: `1.0`.
    #[serde(default = "default_bond_radius_ratio")]
    pub bond_radius_ratio: f64,
    /// Multiplier applied to the maximum bond length when extending MPI
    /// `ghost_cutoff` at setup. Must cover bonded-pair reach (1×) plus
    /// shared-neighbour 1-3 exclusion (2×) plus a safety margin for stretch.
    /// Default: `2.5` — enough for 1-3 exclusion + 25 % bond stretch.
    /// Set to `0.0` to disable the extension (single-process / MPI-1×1×1 only).
    #[serde(default = "default_ghost_cutoff_multiplier")]
    pub ghost_cutoff_multiplier: f64,

    // ── Material-mode inputs ────────────────────────────────────────────────
    /// Young's modulus *E* (Pa). If set, normal & bending stiffness derive from `E`.
    #[serde(default)]
    pub youngs_modulus: Option<f64>,
    /// Shear modulus *G* (Pa). If set, shear & twist stiffness derive from `G`.
    #[serde(default)]
    pub shear_modulus: Option<f64>,

    // ── Direct stiffness overrides ──────────────────────────────────────────
    /// Direct normal stiffness (N/m). Used when `youngs_modulus` is not set.
    #[serde(default)]
    pub normal_stiffness: f64,
    /// Direct shear stiffness (N/m). Used when `shear_modulus` is not set.
    #[serde(default)]
    pub shear_stiffness: f64,
    /// Direct twist (torsion) stiffness (N·m/rad). Used when `shear_modulus` is not set.
    #[serde(default)]
    pub twist_stiffness: f64,
    /// Direct bending stiffness (N·m/rad). Used when `youngs_modulus` is not set.
    #[serde(default)]
    pub bending_stiffness: f64,

    // ── Critical-damping ratios ─────────────────────────────────────────────
    /// Normal damping ratio β ∈ \[0,1\]. Critical damping = 1.0. Default: `0.0`.
    #[serde(default)]
    pub beta_normal: f64,
    /// Shear damping ratio β ∈ \[0,1\]. Default: `0.0`.
    #[serde(default)]
    pub beta_shear: f64,
    /// Twist damping ratio β ∈ \[0,1\]. Default: `0.0`.
    #[serde(default)]
    pub beta_twist: f64,
    /// Bending damping ratio β ∈ \[0,1\]. Default: `0.0`.
    #[serde(default)]
    pub beta_bending: f64,

    // ── Raw damping overrides (optional) ────────────────────────────────────
    /// Raw normal damping *γ_n* (N·s/m). Overrides `beta_normal` when set.
    #[serde(default)]
    pub normal_damping: Option<f64>,
    /// Raw shear damping *γ_t* (N·s/m). Overrides `beta_shear` when set.
    #[serde(default)]
    pub shear_damping: Option<f64>,
    /// Raw twist damping *γ_tor* (N·m·s/rad). Overrides `beta_twist` when set.
    #[serde(default)]
    pub twist_damping: Option<f64>,
    /// Raw bending damping *γ_bend* (N·m·s/rad). Overrides `beta_bending` when set.
    #[serde(default)]
    pub bending_damping: Option<f64>,

    // ── Breakage ────────────────────────────────────────────────────────────
    /// Breakage criterion configuration. See [`breakage::BreakageConfig`] for
    /// the variant menu and TOML syntax. Default: `None` (bonds never break).
    #[serde(default)]
    pub breakage: Option<BreakageConfig>,
    /// Seed for the per-bond Weibull threshold RNG. Sampling is deterministic
    /// given the seed and the bond-creation order. Defaults to `0`.
    #[serde(default)]
    pub seed: u64,

    // ── Plasticity ──────────────────────────────────────────────────────────
    /// Plasticity model configuration. See [`plasticity::PlasticityConfig`].
    /// Default: `None` (every channel is purely elastic).
    #[serde(default)]
    pub plasticity: Option<PlasticityConfig>,

    /// Path to a LAMMPS data file containing a `Bonds` section. On a restart,
    /// see [Restart](crate#restart).
    pub file: Option<String>,
    /// File format identifier. Only `"lammps_data"` is supported.
    pub format: Option<String>,
}

fn default_bond_tolerance() -> f64 {
    1.001
}
fn default_bond_radius_ratio() -> f64 {
    1.0
}
fn default_ghost_cutoff_multiplier() -> f64 {
    2.5
}

// ── Config / bond-file parse errors ─────────────────────────────────────────

/// A descriptive error raised while parsing a bond configuration or the
/// LAMMPS data file it points at.
///
/// Every variant names the offending **section** (and line/field where
/// applicable) so a user who mistyped a config sees an actionable message
/// instead of a raw `.unwrap()`/`.expect()` panic and a Rust backtrace.
/// Scientists judge robustness by error quality: a mistyped config should
/// read like `Bonds section, line 5: field 'tag1' = "x" is not a valid
/// integer atom tag`, not `thread 'main' panicked at ...`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BondConfigError {
    /// `format = "..."` named an unsupported bond-file format.
    UnsupportedFormat {
        /// The offending format string from the config.
        format: String,
    },
    /// The bond file could not be opened.
    FileOpen {
        /// Path from `file = "..."`.
        path: String,
        /// Underlying OS error text.
        source: String,
    },
    /// An I/O error occurred while reading a line of the bond file.
    FileRead {
        /// Path from `file = "..."`.
        path: String,
        /// Underlying OS error text.
        source: String,
    },
    /// A data line in the `Bonds` section had fewer than the four required
    /// columns (`bond-id  bond-type  atom-tag-1  atom-tag-2`).
    BondsMissingField {
        /// 1-based line number within the file.
        line: usize,
        /// Number of whitespace-separated columns actually present.
        found: usize,
        /// The raw offending line (trimmed).
        content: String,
    },
    /// A numeric field in the `Bonds` section could not be parsed as an
    /// integer.
    BondsFieldParse {
        /// 1-based line number within the file.
        line: usize,
        /// Which required field failed (`"tag1"` or `"tag2"`).
        field: &'static str,
        /// The raw value that failed to parse.
        value: String,
    },
}

impl std::fmt::Display for BondConfigError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            BondConfigError::UnsupportedFormat { format } => write!(
                f,
                "BondConfig: unsupported bond-file format {:?} \
                 (supported: \"lammps_data\")",
                format
            ),
            BondConfigError::FileOpen { path, source } => write!(
                f,
                "BondConfig: failed to open bond file '{}': {}",
                path, source
            ),
            BondConfigError::FileRead { path, source } => write!(
                f,
                "BondConfig: failed to read bond file '{}': {}",
                path, source
            ),
            BondConfigError::BondsMissingField {
                line,
                found,
                content,
            } => write!(
                f,
                "Bonds section, line {}: expected at least 4 columns \
                 (bond-id bond-type atom-tag-1 atom-tag-2), found {}: '{}'",
                line, found, content
            ),
            BondConfigError::BondsFieldParse { line, field, value } => write!(
                f,
                "Bonds section, line {}: field '{}' = {:?} is not a valid \
                 non-negative integer",
                line, field, value
            ),
        }
    }
}

impl std::error::Error for BondConfigError {}

/// One parsed bond record from the `Bonds` section, before it is resolved
/// against the local atom map. Fields mirror the LAMMPS data columns
/// `bond-id  bond-type  atom-tag-1  atom-tag-2` (the id column is not kept).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RawBond {
    /// Bond type id (column 2); defaults to `0` when non-numeric/blank.
    pub bond_type: u32,
    /// Global tag of the first bonded atom (column 3).
    pub tag1: u32,
    /// Global tag of the second bonded atom (column 4).
    pub tag2: u32,
}

/// Locate and parse the `Bonds` section out of a slice of LAMMPS-data lines.
///
/// Returns:
/// - `Ok(None)` when there is no `Bonds` section at all (a valid file that
///   simply carries no explicit bonds — nothing to load, not an error);
/// - `Ok(Some(bonds))` on success;
/// - `Err(BondConfigError)` with a descriptive, section/line/field-scoped
///   message when a data line is malformed.
///
/// Blank lines, comment lines (`#`), and the section header line itself are
/// skipped. Parsing of a section stops at the next recognised section header.
/// This is the panic-free replacement for the previous `.expect()`-based
/// inline parse, and is what the config-robustness tests exercise directly.
pub fn parse_bonds_section(lines: &[String]) -> Result<Option<Vec<RawBond>>, BondConfigError> {
    const SECTION_HEADERS: [&str; 8] = [
        "Atoms",
        "Velocities",
        "Bonds",
        "Angles",
        "Dihedrals",
        "Impropers",
        "Masses",
        "Pair Coeffs",
    ];
    let is_section_header = |line: &str| -> bool {
        let t = line.trim();
        SECTION_HEADERS.iter().any(|h| t.starts_with(h))
    };

    // Find the last `Bonds` header (mirrors prior behaviour).
    let mut bonds_start = None;
    for (i, line) in lines.iter().enumerate() {
        if line.trim().starts_with("Bonds") {
            bonds_start = Some(i + 1);
        }
    }
    let bonds_start = match bonds_start {
        Some(s) => s,
        None => return Ok(None),
    };

    let mut bonds = Vec::new();
    for i in bonds_start..lines.len() {
        let t = lines[i].trim();
        if t.is_empty() {
            continue;
        }
        if is_section_header(t) {
            break;
        }
        if t.starts_with('#') {
            continue;
        }

        let fields: Vec<&str> = t.split_whitespace().collect();
        if fields.len() < 4 {
            return Err(BondConfigError::BondsMissingField {
                line: i + 1,
                found: fields.len(),
                content: t.to_string(),
            });
        }

        // Column 2 (bond-type) is optional/lenient: default to 0 when blank
        // or non-numeric, matching the historical `.unwrap_or(0)`.
        let bond_type: u32 = fields[1].parse().unwrap_or(0);
        let tag1: u32 = fields[2]
            .parse()
            .map_err(|_| BondConfigError::BondsFieldParse {
                line: i + 1,
                field: "tag1",
                value: fields[2].to_string(),
            })?;
        let tag2: u32 = fields[3]
            .parse()
            .map_err(|_| BondConfigError::BondsFieldParse {
                line: i + 1,
                field: "tag2",
                value: fields[3].to_string(),
            })?;

        bonds.push(RawBond {
            bond_type,
            tag1,
            tag2,
        });
    }

    Ok(Some(bonds))
}

impl Default for BondConfig {
    fn default() -> Self {
        BondConfig {
            auto_bond: false,
            bond_tolerance: 1.001,
            bond_radius_ratio: 1.0,
            ghost_cutoff_multiplier: 2.5,
            youngs_modulus: None,
            shear_modulus: None,
            normal_stiffness: 0.0,
            shear_stiffness: 0.0,
            twist_stiffness: 0.0,
            bending_stiffness: 0.0,
            beta_normal: 0.0,
            beta_shear: 0.0,
            beta_twist: 0.0,
            beta_bending: 0.0,
            normal_damping: None,
            shear_damping: None,
            twist_damping: None,
            bending_damping: None,
            breakage: None,
            seed: 0,
            plasticity: None,
            file: None,
            format: None,
        }
    }
}

// ── BondHistoryStore ────────────────────────────────────────────────────────

/// Per-bond history: accumulated shear displacement, total rotation angle,
/// per-bond sampled failure thresholds, and plastic-state vectors.
///
/// `delta_t`, `delta_theta` and `theta_p_bend` are lab-frame vectors that turn with the
/// bond each step; `axis` is the bond direction they were last expressed in.
/// `delta_theta` integrates `ω_rel · dt`; its split into twist (along n̂) and
/// bending (⊥ n̂) components is done on-the-fly each step.
/// `thresholds` are drawn once at bond creation from
/// [`breakage::ThresholdDistribution`] and never resampled; their meaning
/// depends on the active criterion (see [`breakage::BondThresholds`]).
/// `theta_p_bend` and `eps_p_axial` are the kinematic plastic anchors for
/// the bending and axial channels respectively (see [`plasticity`]); zero
/// when the corresponding channel is purely elastic. `theta_max_bend` and
/// `eps_max_axial` are the largest kinematic strain magnitudes the bond
/// has ever reached on each channel, used to evaluate the monotonic
/// hardening envelope under kinematic hardening.
#[derive(Clone, Debug)]
pub struct BondHistoryEntry {
    /// Global tag of the bonded partner.
    pub partner_tag: u32,
    /// Accumulated tangential displacement **Δs** (m), ⊥ to current bond axis.
    pub delta_t: [f64; 3],
    /// Accumulated relative rotation angle **Δθ** (rad) — full vector; the
    /// along-n̂ and ⊥-n̂ components are extracted each step.
    pub delta_theta: [f64; 3],
    /// Per-bond sampled failure thresholds, indexed by criterion (up to four).
    pub thresholds: [f64; 4],
    /// Plastic-bending kinematic anchor, ⊥ to bond axis. Zero ⇒ no plastic flow yet.
    pub theta_p_bend: [f64; 3],
    /// Plastic-axial kinematic anchor (signed scalar). Zero ⇒ no plastic flow yet.
    pub eps_p_axial: f64,
    /// Largest `|θ_bend|` ever reached on this bond (≥ 0).
    pub theta_max_bend: f64,
    /// Largest `|ε_axial|` ever reached on this bond (≥ 0).
    pub eps_max_axial: f64,
    /// Unit bond axis at the last force evaluation, lower to higher tag; zero before the first.
    pub axis: [f64; 3],
}

/// Rotation of a bond frame over one step: `from` onto `to`, then a spin about `to`.
struct BondRotation {
    tilt: [f64; 3],
    cos_tilt: f64,
    axis: [f64; 3],
    sin_spin: f64,
    cos_spin: f64,
}

impl BondRotation {
    fn new(from: [f64; 3], to: [f64; 3], spin: f64) -> Self {
        let (sin_spin, cos_spin) = spin.sin_cos();
        BondRotation {
            tilt: cross(from, to),
            cos_tilt: dot(from, to),
            axis: to,
            sin_spin,
            cos_spin,
        }
    }

    fn apply(&self, v: [f64; 3]) -> [f64; 3] {
        // Rodrigues' formula twice; 1 + cos_tilt vanishes only if the bond reverses in one step.
        let side = cross(self.tilt, v);
        let along = dot(self.tilt, v) / (1.0 + self.cos_tilt).max(f64::EPSILON);
        let v = [0, 1, 2].map(|d| v[d] * self.cos_tilt + side[d] + self.tilt[d] * along);
        let side = cross(self.axis, v);
        let along = dot(self.axis, v) * (1.0 - self.cos_spin);
        [0, 1, 2].map(|d| v[d] * self.cos_spin + side[d] * self.sin_spin + self.axis[d] * along)
    }
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Whether this run, or a run it restarted from, asked for bonds.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum BondRequest {
    /// The checkpoint predates this record.
    Unknown,
    Never,
    Made,
}

impl BondRequest {
    const ALL: [Self; 3] = [Self::Unknown, Self::Never, Self::Made];

    /// First value of a packed row without bonds; its integer part is the bond count.
    fn empty_row(self) -> f64 {
        match self {
            Self::Unknown => 0.0,
            Self::Never => -0.25,
            Self::Made => -0.5,
        }
    }

    fn from_row(first: f64) -> Self {
        Self::ALL
            .into_iter()
            .find(|request| request.empty_row() == first)
            .unwrap_or(Self::Made)
    }
}

/// Per-atom list of [`BondHistoryEntry`], kept in sync with [`BondStore`].
pub struct BondHistoryStore {
    /// Outer index = local atom index; inner vec = one entry per bond on that atom.
    pub history: Vec<Vec<BondHistoryEntry>>,
    /// Saved in every row; `None` until setup decides or a checkpoint row is read.
    request: Option<BondRequest>,
}

impl BondHistoryStore {
    /// Creates an empty bond history store.
    pub fn new() -> Self {
        BondHistoryStore {
            history: Vec::new(),
            request: None,
        }
    }
}

impl AtomData for BondHistoryStore {
    fn as_any(&self) -> &dyn Any {
        self
    }
    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn snapshot(&self) -> Box<dyn AtomData> {
        Box::new(BondHistoryStore {
            history: self.history.clone(),
            request: self.request,
        })
    }

    fn len(&self) -> usize {
        self.history.len()
    }

    unsafe fn push_default(&mut self) {
        self.history.push(Vec::new());
    }

    unsafe fn truncate(&mut self, n: usize) {
        self.history.resize_with(n, Vec::new);
        self.history.truncate(n);
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        if i < self.history.len() {
            self.history.swap_remove(i);
        }
    }

    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        let new_history: Vec<Vec<BondHistoryEntry>> =
            perm.iter().map(|&p| self.history[p].clone()).collect();
        self.history[..n].clone_from_slice(&new_history);
    }

    /// Wire format: `[-count, (partner_tag, dt[3], dθ[3], thr[4], θ_p_bend[3],
    /// ε_p_axial, θ_max_bend, ε_max_axial, axis[3]) × count]` — `1 + 20 × count` f64s.
    /// A positive count marks checkpoints without `axis`, 17 values per bond.
    /// A row without bonds is the single value of `BondRequest::empty_row`.
    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        if let Some(list) = self.history.get(i).filter(|list| !list.is_empty()) {
            buf.push(-(list.len() as f64));
            for e in list {
                buf.push(e.partner_tag as f64);
                buf.push(e.delta_t[0]);
                buf.push(e.delta_t[1]);
                buf.push(e.delta_t[2]);
                buf.push(e.delta_theta[0]);
                buf.push(e.delta_theta[1]);
                buf.push(e.delta_theta[2]);
                buf.push(e.thresholds[0]);
                buf.push(e.thresholds[1]);
                buf.push(e.thresholds[2]);
                buf.push(e.thresholds[3]);
                buf.push(e.theta_p_bend[0]);
                buf.push(e.theta_p_bend[1]);
                buf.push(e.theta_p_bend[2]);
                buf.push(e.eps_p_axial);
                buf.push(e.theta_max_bend);
                buf.push(e.eps_max_axial);
                buf.extend_from_slice(&e.axis);
            }
        } else {
            buf.push(self.request.unwrap_or(BondRequest::Unknown).empty_row());
        }
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.request = self.request.max(Some(BondRequest::from_row(buf[0])));
        let has_axis = buf[0] < 0.0;
        let count = buf[0].abs() as usize;
        let mut list = Vec::with_capacity(count);
        let mut pos = 1;
        for _ in 0..count {
            let partner_tag = buf[pos] as u32;
            let delta_t = [buf[pos + 1], buf[pos + 2], buf[pos + 3]];
            let delta_theta = [buf[pos + 4], buf[pos + 5], buf[pos + 6]];
            let thresholds = [buf[pos + 7], buf[pos + 8], buf[pos + 9], buf[pos + 10]];
            let theta_p_bend = [buf[pos + 11], buf[pos + 12], buf[pos + 13]];
            let eps_p_axial = buf[pos + 14];
            let theta_max_bend = buf[pos + 15];
            let eps_max_axial = buf[pos + 16];
            pos += 17;
            let mut axis = [0.0; 3];
            if has_axis {
                axis.copy_from_slice(&buf[pos..pos + 3]);
                pos += 3;
            }
            list.push(BondHistoryEntry {
                partner_tag,
                delta_t,
                delta_theta,
                thresholds,
                theta_p_bend,
                eps_p_axial,
                theta_max_bend,
                eps_max_axial,
                axis,
            });
        }
        self.history.push(list);
        pos
    }
}

// ── BondBreakage (active criterion) ─────────────────────────────────────────

/// Active breakage criterion plus the global seed used to derive per-bond
/// threshold draws. Built once at setup from [`BondConfig::breakage`] and
/// `BondConfig::seed`, consumed by [`init_bond_history`] and [`bond_force`].
///
/// Per-bond `u`-sample draws are **deterministic in `(min(tag_a, tag_b),
/// max(tag_a, tag_b), seed)`** via [`breakage::per_bond_uniform_samples`]
/// — independent of which rank owns the bond, in which order bonds are
/// visited, and how the simulation is decomposed across MPI processes.
pub struct BondBreakage {
    /// Run-time criterion trait object. `Unbreakable` when no `[bonds.breakage]`
    /// section is present.
    pub criterion: Box<dyn BreakageCriterion>,
    /// Global seed for the per-bond threshold sampler. Two simulations with
    /// the same seed and the same bond topology produce identical per-bond
    /// thresholds even when run with different MPI decompositions.
    pub seed: u64,
}

impl Default for BondBreakage {
    fn default() -> Self {
        BondBreakage {
            criterion: Box::new(Unbreakable),
            seed: 0,
        }
    }
}

/// Setup system: builds [`BondBreakage`] from [`BondConfig::breakage`] and
/// `BondConfig::seed`. Runs once during `PostSetup`, after [`Config::load`]
/// has populated `BondConfig`.
pub fn init_breakage(bond_config: Res<BondConfig>, mut breakage: ResMut<BondBreakage>) {
    breakage.criterion = match &bond_config.breakage {
        Some(cfg) => cfg.build(),
        None => Box::new(Unbreakable),
    };
    breakage.seed = bond_config.seed;
}

// ── BondPlasticity (active plasticity model) ────────────────────────────────

/// Active plasticity model. Built once at setup from [`BondConfig::plasticity`]
/// and consumed by [`bond_force`].
#[derive(Default)]
pub struct BondPlasticity {
    /// Run-time plasticity state. Defaults to no plasticity.
    pub model: BondPlasticityModel,
}

/// Setup system: builds [`BondPlasticity`] from [`BondConfig::plasticity`].
/// Runs once during `PostSetup`.
pub fn init_plasticity(bond_config: Res<BondConfig>, mut plasticity: ResMut<BondPlasticity>) {
    plasticity.model = BondPlasticityModel::from_config(
        bond_config.plasticity.as_ref(),
        bond_config.youngs_modulus,
    );
}

// ── BondMetrics ─────────────────────────────────────────────────────────────

/// Accumulated per-step bond metrics, exposed via the thermo system.
#[derive(Default)]
pub struct BondMetrics {
    /// Sum of `δ / r₀` (axial strain) over all active bonds this step.
    pub strain_sum: f64,
    /// Number of active bonds evaluated this step.
    pub bond_count: usize,
    /// Number of bonds broken during this step whose lower-tag atom is on this rank.
    pub bonds_broken_this_step: usize,
    /// Number of bonds this rank has counted as broken since the start of the run.
    pub total_bonds_broken: usize,
    /// Number of bonds skipped this step because the partner atom was not
    /// present as a local or ghost. Non-zero means `ghost_cutoff` is too
    /// small — bump `ghost_cutoff_multiplier` in `[bonds]`.
    pub missing_partner_skips: usize,
    /// Whether a rank-0 warning has already been printed; prevents flooding.
    pub warned_missing_partner: bool,
}

impl BondMetrics {
    /// Sum cumulative broken bonds across all ranks; every rank must participate.
    pub fn global_bonds_broken(&self, comm: &CommResource) -> usize {
        if comm.size() == 1 {
            return self.total_bonds_broken;
        }
        comm.all_reduce_sum_f64(self.total_bonds_broken as f64) as usize
    }
}

// ── Plugin ──────────────────────────────────────────────────────────────────

/// Plugin that enables BPM bond forces between DEM particles.
pub struct DemBondPlugin;

impl Plugin for DemBondPlugin {
    fn default_config(&self) -> Option<&str> {
        Some(
            r#"[bonds]
# auto_bond = false
# bond_tolerance = 1.001
# bond_radius_ratio = 1.0
# ghost_cutoff_multiplier = 2.5   # MPI: extends ghost skin to cover bond + 1-3 reach
#
# Material mode (paper-standard beam theory):
# youngs_modulus = 1.0e9
# shear_modulus  = 4.0e8
#
# Direct stiffness overrides (used when E/G are not set):
# normal_stiffness  = 0.0   # N/m
# shear_stiffness   = 0.0   # N/m
# twist_stiffness   = 0.0   # N·m/rad
# bending_stiffness = 0.0   # N·m/rad
#
# Damping ratios (critical = 1.0):
# beta_normal  = 0.0
# beta_shear   = 0.0
# beta_twist   = 0.0
# beta_bending = 0.0
#
# Raw damping overrides (optional):
# normal_damping  = 0.0
# shear_damping   = 0.0
# twist_damping   = 0.0
# bending_damping = 0.0
#
# Per-bond Weibull RNG seed (deterministic given the seed):
# seed = 0
#
# Breakage criterion (omit to leave bonds unbreakable). See
# `breakage::BreakageConfig` for the variant menu. Example — stress-based
# combined (Guo / Potyondy-Cundall):
# [bonds.breakage]
# kind    = "combined_stress"
# tensile = { kind = "constant", value = 5.0e7 }
# shear   = { kind = "constant", value = 3.0e7 }
#
# Each threshold accepts one of two distributions (`kind`):
#   constant   — same value for every bond:
#     { kind = "constant", value = 5.0e7 }
#   weibull    — length-scaled 2-parameter Weibull (weakest-link size effect):
#     { kind = "weibull", mean = 5.0e7, m = 8.0, l_calib = 0.020, l_min = 0.0 }
#
# Plasticity (omit for purely elastic bonds). Both `bending` and `axial`
# channels are independently optional. Examples:
# [bonds.plasticity.bending]
# kind         = "guo_bending"      # elastic-perfectly-plastic, cap M^p = (4/3) sigma_0 r_b^3
# yield_stress = 1.23e8
# # ...or the Guo 2018 trilinear envelope (Eq. 32; needs [bonds].youngs_modulus):
# # kind         = "guo_trilinear"  # elastic -> K_e/2 elasto-plastic -> perfectly plastic
# # yield_stress = 1.23e8
# # ...or an arbitrary piecewise-linear bending envelope (extreme-fibre strain):
# # kind               = "piecewise"
# # breakpoint_strains = [0.01, 0.02]
# # slope_multipliers  = [0.5, 0.0]
# [bonds.plasticity.axial]
# kind                = "piecewise"
# breakpoint_strains  = [0.01, 0.02, 0.03]
# slope_multipliers   = [0.5, 0.1, 0.0]"#,
        )
    }

    fn build(&self, app: &mut App) {
        app.add_plugins(soil_core::BondPlugin);
        app.add_plugins(VirialStressPlugin);
        Config::load::<BondConfig>(app, "bonds");
        app.add_resource(BondMetrics::default());
        app.add_resource(BondBreakage::default());
        app.add_resource(BondPlasticity::default());
        app.add_resource(BondRemovals::default());
        soil_core::register_atom_data!(app, BondHistoryStore::new());
        let after_checkpoint_loader = app.get_resource_ref::<RestartConfig>().is_some();
        app.add_resource(BondCreation {
            after_checkpoint_loader,
            allowed: true,
        });
        // Setup systems of one set run in registration order, so these precede bond creation.
        app.add_setup_system(
            drop_one_sided_bonds.run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            decide_bond_creation.run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            auto_bond_touching
                .label(AUTO_BOND)
                .run_if(bond_creation_allowed)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            load_bonds_from_file
                .label(LOAD_BONDS)
                .after(AUTO_BOND)
                .run_if(bond_creation_allowed)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(limit_timestep_for_bonds, ScheduleSetupSet::PostSetup);
        app.add_setup_system(
            require_newton_for_bonds
                .after(AUTO_BOND)
                .after(LOAD_BONDS)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        // ghost_cutoff must cover bond length (bonded partners across ranks)
        // AND 2× bond length (shared-neighbour 1-3 exclusion at rank boundaries).
        // Must run AFTER bonds are created and BEFORE neighbor_setup bakes the
        // ghost_cutoff into the bin grid / borders skin.
        app.add_setup_system(
            extend_ghost_cutoff_for_bonds
                .label(BOND_GHOST_CUTOFF)
                .after(AUTO_BOND)
                .after(LOAD_BONDS)
                .before(NEIGHBOR_SETUP)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            init_breakage
                .label(BOND_BREAKAGE_INIT)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            init_plasticity
                .label(BOND_PLASTICITY_INIT)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            init_bond_history
                .after(BOND_BREAKAGE_INIT)
                .after(AUTO_BOND)
                .after(LOAD_BONDS)
                .run_if(first_stage_only()),
            ScheduleSetupSet::PostSetup,
        );
        app.add_update_system(zero_bond_metrics, ParticleSimScheduleSet::PreForce);
        app.add_update_system(bond_force.label(BOND_FORCE), ParticleSimScheduleSet::Force);
        app.add_update_system(output_bond_metrics, ParticleSimScheduleSet::PostForce);
    }

    fn try_build(&self, app: &mut App) -> Result<(), AppError> {
        let config = Config::try_load::<BondConfig>(app, "bonds")
            .map_err(|error| AppError::message(error.to_string()))?;
        if let Some(path) = config.file.as_deref() {
            read_and_parse_bonds(path, config.format.as_deref().unwrap_or("lammps_data"))
                .map_err(|error| AppError::message(error.to_string()))?;
        }
        self.build(app);
        Ok(())
    }
}

// ── Setup systems ───────────────────────────────────────────────────────────

/// Whether setup may create the configured bonds.
struct BondCreation {
    after_checkpoint_loader: bool,
    allowed: bool,
}

/// Removes checkpointed bonds that only one of their particles holds; such a bond had ended.
fn drop_one_sided_bonds(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Write<BondStore>, Write<BondHistoryStore>)>,
    restart: Option<Res<RestartConfig>>,
    comm: Res<CommResource>,
) {
    if !restart.is_some_and(|config| config.read) {
        return;
    }
    particles.with(|(mut bonds, mut history)| {
        let tags = &atoms.tag[..atoms.nlocal() as usize];
        let rows = tags.iter().zip(&bonds.bonds);
        let rows = rows.flat_map(|(&tag, list)| {
            list.iter()
                .flat_map(move |b| [tag as f64, b.partner_tag as f64])
        });
        let rows = gather_rows(&comm, rows.collect());
        let ends = rows
            .chunks_exact(2)
            .map(|row| (row[0] as u32, row[1] as u32));
        let ends: HashSet<(u32, u32)> = ends.collect();
        let mut dropped = 0;
        for (i, &tag) in tags.iter().enumerate() {
            let whole = |partner: u32| ends.contains(&(partner, tag));
            let before = bonds.bonds[i].len();
            bonds.bonds[i].retain(|b| whole(b.partner_tag));
            history.history[i].retain(|h| whole(h.partner_tag));
            dropped += before - bonds.bonds[i].len();
        }
        let dropped = comm.all_reduce_sum_f64(dropped as f64);
        if dropped > 0.0 && comm.rank() == 0 {
            println!("DemBond: removed {dropped} ended bonds that the checkpoint still held");
        }
    });
}

/// Applies the [restart rule](crate#restart) to the checkpoint state of all ranks.
fn decide_bond_creation(
    particles: ParticlesWith<'_, (Read<BondStore>, Write<BondHistoryStore>)>,
    bond_config: Res<BondConfig>,
    restart: Option<Res<RestartConfig>>,
    comm: Res<CommResource>,
    mut creation: ResMut<BondCreation>,
) {
    assert!(
        creation.after_checkpoint_loader || !restart.is_some_and(|config| config.read),
        "[restart] read = true needs DemBondPlugin to be added after PrintPlugin or CorePlugins"
    );
    particles.with(|(bonds, mut history)| {
        let entries: usize = bonds.bonds.iter().map(Vec::len).sum();
        // Each bond is stored with both of its atoms.
        let kept = comm.all_reduce_sum_f64(entries as f64) / 2.0;
        // Later requests have lower row values; 1 stands for a rank that read no row.
        let row = history.request.map_or(1.0, BondRequest::empty_row);
        let row = comm.all_reduce_min_f64(row);
        let saved = (row <= 0.0).then(|| BondRequest::from_row(row));

        let wanted = bond_config.auto_bond || bond_config.file.is_some();
        let refusal = refuse_bond_creation(saved, kept);
        creation.allowed = refusal.is_none();
        history.request = Some(if wanted || kept > 0.0 {
            BondRequest::Made
        } else {
            saved.unwrap_or(BondRequest::Never)
        });
        if let Some(reason) = refusal.filter(|_| wanted && comm.rank() == 0) {
            println!("DemBond: [bonds] auto_bond and file ignored on this restart: {reason}");
        }
    });
}

/// Why a restart may not create bonds, given the saved request and the number of saved bonds.
fn refuse_bond_creation(saved: Option<BondRequest>, bonds: f64) -> Option<String> {
    if bonds > 0.0 {
        return Some(format!("kept the {bonds} bonds of the checkpoint"));
    }
    match saved {
        None | Some(BondRequest::Never) => None,
        Some(BondRequest::Made) => Some(
            "bonds were configured before the checkpoint and none are left; \
             broken bonds are not created again"
                .to_string(),
        ),
        Some(BondRequest::Unknown) => Some(
            "the checkpoint has no bonds and is too old to tell whether they broke; \
             to bond this state, repeat the run that wrote it with this version of DIRT"
                .to_string(),
        ),
    }
}

fn bond_creation_allowed(creation: Res<BondCreation>) -> bool {
    creation.allowed
}

/// Adds a bond unless the pair has one, whose type then changes; returns whether it was added.
fn add_bond(bonds: &mut Vec<BondEntry>, new: BondEntry) -> bool {
    if let Some(bond) = bonds.iter_mut().find(|b| b.partner_tag == new.partner_tag) {
        bond.bond_type = new.bond_type;
        return false;
    }
    bonds.push(new);
    true
}

/// One particle as every rank sees it during bond creation.
struct Bead {
    tag: u32,
    radius: f64,
    pos: [f64; 3],
}

/// Concatenates the rows of all ranks, in rank order, on every rank.
fn gather_rows(comm: &CommResource, mut rows: Vec<f64>) -> Vec<f64> {
    if comm.rank() == 0 {
        for rank in 1..comm.size() {
            rows.extend(comm.recv_f64(rank));
        }
        for rank in 1..comm.size() {
            comm.send_f64(rank, &rows);
        }
        return rows;
    }
    comm.send_f64(0, &rows);
    comm.recv_f64(0)
}

/// Collects the particles of all ranks, because no ghosts exist while bonds are created.
fn gather_beads(comm: &CommResource, atoms: &Atom, dem: &DemAtom) -> Vec<Bead> {
    let rows: Vec<f64> = (0..atoms.nlocal() as usize)
        .flat_map(|i| {
            let [x, y, z] = atoms.pos[i].map(|x| x as f64);
            [atoms.tag[i] as f64, dem.radius[i], x, y, z]
        })
        .collect();
    let rows = gather_rows(comm, rows);
    rows.chunks_exact(5)
        .map(|row| Bead {
            tag: row[0] as u32,
            radius: row[1],
            pos: [row[2], row[3], row[4]],
        })
        .collect()
}

/// Distance between two points, to the nearest image on periodic axes.
fn nearest_distance(domain: &Domain, a: [f64; 3], b: [f64; 3]) -> f64 {
    let periodic = domain.periodic_flags();
    let mut d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    for k in 0..3 {
        if periodic[k] {
            d[k] -= domain.size[k] * (d[k] / domain.size[k]).round();
        }
    }
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

/// Beads ordered along x, to find those near a point without a search over all pairs.
struct SortedBeads<'a> {
    beads: &'a [Bead],
    /// `(x within the box, index into beads)` in ascending order.
    order: Vec<(f64, usize)>,
    low: f64,
    /// Box length along x, or `None` if x is not periodic.
    period: Option<f64>,
}

impl<'a> SortedBeads<'a> {
    fn new(beads: &'a [Bead], domain: &Domain) -> Self {
        let mut sorted = SortedBeads {
            beads,
            order: Vec::new(),
            low: domain.boundaries_low[0],
            period: domain.is_periodic(0).then_some(domain.size[0]),
        };
        let keys = beads.iter().enumerate();
        sorted.order = keys.map(|(i, b)| (sorted.key(b.pos[0]), i)).collect();
        sorted.order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        sorted
    }

    fn key(&self, x: f64) -> f64 {
        let x = x - self.low;
        self.period.map_or(x, |period| x.rem_euclid(period))
    }

    /// Beads whose nearest image lies within `reach` of `x` along x, in ascending index order.
    fn near(&self, x: f64, reach: f64) -> impl Iterator<Item = &'a Bead> {
        let x = self.key(x);
        let period = self.period.unwrap_or(0.0);
        let images: &[f64] = if self.period.is_some() {
            &[-1.0, 0.0, 1.0]
        } else {
            &[0.0]
        };
        let mut found = Vec::new();
        for image in images {
            let x = x + image * period;
            let start = self.order.partition_point(|&(key, _)| key < x - reach);
            let near = self.order[start..].iter();
            found.extend(
                near.take_while(|(key, _)| *key <= x + reach)
                    .map(|&(_, i)| i),
            );
        }
        found.sort_unstable();
        found.dedup();
        let beads = self.beads;
        found.into_iter().map(move |i| &beads[i])
    }
}

/// Bonds initially touching particles, on any ranks and across periodic faces.
pub fn auto_bond_touching(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Write<BondStore>)>,
    bond_config: Res<BondConfig>,
    comm: Res<CommResource>,
    domain: Res<soil_core::Domain>,
) {
    if !bond_config.auto_bond {
        return;
    }

    particles.with(|(dem, mut bond_store)| {
        let nlocal = atoms.nlocal() as usize;
        while bond_store.bonds.len() < nlocal {
            bond_store.bonds.push(Vec::new());
        }

        let tol = bond_config.bond_tolerance;
        let beads = gather_beads(&comm, &atoms, &dem);
        let sorted = SortedBeads::new(&beads, &domain);
        let max_radius = beads.iter().map(|b| b.radius).fold(0.0, f64::max);
        let mut entries = 0u64;

        for i in 0..nlocal {
            let pos = atoms.pos[i].map(|x| x as f64);
            // The margin covers the rounding of the wrapped x coordinate.
            let reach = (dem.radius[i] + max_radius) * tol * (1.0 + 1.0e-6);
            for bead in sorted.near(pos[0], reach) {
                let dist = nearest_distance(&domain, pos, bead.pos);
                if bead.tag != atoms.tag[i] && dist <= (dem.radius[i] + bead.radius) * tol {
                    bond_store.bonds[i].push(BondEntry {
                        partner_tag: bead.tag,
                        bond_type: 0,
                        r0: dist,
                    });
                    entries += 1;
                }
            }
        }

        // Each bond is stored with both of its atoms.
        let bonds = comm.all_reduce_sum_f64(entries as f64) / 2.0;
        if comm.rank() == 0 {
            println!("DemBond: auto-bonded {bonds} pairs");
        }
    });
}

/// Loads the bonds listed in a LAMMPS data file, whichever ranks hold their particles.
///
/// The rest length is the distance to the nearest image on periodic axes. A pair that
/// `auto_bond` or an earlier line has bonded keeps one bond, with the type of the last line.
pub fn load_bonds_from_file(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Write<BondStore>)>,
    bond_config: Res<BondConfig>,
    comm: Res<CommResource>,
    domain: Res<soil_core::Domain>,
) {
    let file_path = match bond_config.file.as_deref() {
        Some(p) => p,
        None => return,
    };
    let format = bond_config.format.as_deref().unwrap_or("lammps_data");

    // Read + parse the Bonds section through the panic-free path. Any malformed
    // config (unsupported format, unreadable file, unparseable Bonds line)
    // surfaces as a descriptive, section/line/field-scoped error — never a raw
    // `.expect()` backtrace.
    let raw_bonds = match read_and_parse_bonds(file_path, format) {
        Ok(Some(b)) => b,
        Ok(None) => {
            if comm.rank() == 0 {
                println!(
                    "DemBond: no Bonds section found in '{}', skipping",
                    file_path
                );
            }
            return;
        }
        Err(e) => {
            panic!("DemBondPlugin preflight should reject invalid bond files: {e}");
        }
    };

    let nlocal = atoms.nlocal() as usize;
    let mut tag_to_local: HashMap<u32, usize> = HashMap::with_capacity(nlocal);
    for i in 0..nlocal {
        tag_to_local.insert(atoms.tag[i], i);
    }

    particles.with(|(dem, mut bond_store)| {
        while bond_store.bonds.len() < nlocal {
            bond_store.bonds.push(Vec::new());
        }

        let beads = gather_beads(&comm, &atoms, &dem);
        let positions: HashMap<u32, [f64; 3]> = beads.iter().map(|b| (b.tag, b.pos)).collect();
        let mut listed = 0u64;
        let mut entries = 0u64;

        for RawBond {
            bond_type,
            tag1,
            tag2,
        } in raw_bonds
        {
            let (Some(&pos1), Some(&pos2)) = (positions.get(&tag1), positions.get(&tag2)) else {
                continue;
            };
            let r0 = nearest_distance(&domain, pos1, pos2);
            for (tag, partner_tag) in [(tag1, tag2), (tag2, tag1)] {
                if let Some(&i) = tag_to_local.get(&tag) {
                    let bond = BondEntry {
                        partner_tag,
                        bond_type,
                        r0,
                    };
                    entries += u64::from(add_bond(&mut bond_store.bonds[i], bond));
                }
            }
            listed += 1;
        }

        // Each bond is stored with both of its atoms.
        let bonds = comm.all_reduce_sum_f64(entries as f64) / 2.0;
        if comm.rank() == 0 {
            println!("DemBond: loaded {bonds} bonds from LAMMPS data file '{file_path}'");
            let repeated = listed as f64 - bonds;
            if repeated > 0.0 {
                println!("DemBond: {repeated} listed pairs already had a bond and keep one");
            }
        }
    });
}

/// Read `file_path` (whose `format` has already been pulled from the config)
/// and parse its `Bonds` section, returning a descriptive [`BondConfigError`]
/// for every failure mode instead of panicking or terminating the process.
///
/// `Ok(None)` means the file parsed cleanly but carries no `Bonds` section
/// (nothing to load); `Ok(Some(_))` returns the parsed records. This is the
/// I/O half of the parse path — the pure text half lives in
/// [`parse_bonds_section`], which the config-robustness tests drive directly.
fn read_and_parse_bonds(
    file_path: &str,
    format: &str,
) -> Result<Option<Vec<RawBond>>, BondConfigError> {
    if format != "lammps_data" {
        return Err(BondConfigError::UnsupportedFormat {
            format: format.to_string(),
        });
    }
    let file = File::open(file_path).map_err(|e| BondConfigError::FileOpen {
        path: file_path.to_string(),
        source: e.to_string(),
    })?;
    let reader = BufReader::new(file);
    let mut lines = Vec::new();
    for l in reader.lines() {
        let l = l.map_err(|e| BondConfigError::FileRead {
            path: file_path.to_string(),
            source: e.to_string(),
        })?;
        lines.push(l);
    }
    parse_bonds_section(&lines)
}

/// Bound on the fastest rate of the bonds of one particle, per unit of mass.
///
/// `ends` holds the coefficients of the normal, shear, bending and twisting springs (or dampers)
/// of each bond, and its length. The bound is the largest row sum of the mass-scaled matrix, with
/// rotations measured in lengths `√(I/m)`.
fn bond_rate(ends: impl Iterator<Item = ([f64; 4], f64)>, mass: f64, inertia: f64) -> f64 {
    let scale = (inertia / mass).sqrt();
    let (mut push, mut turn) = (0.0, 0.0);
    for ([normal, shear, bending, twist], length) in ends {
        push += 2.0 * normal.max(shear) + shear * length / scale;
        let lever = 0.5 * shear * length * length;
        turn += 2.0 * bending.max(twist) + lever + shear * length * scale;
    }
    f64::max(push / mass, turn / inertia)
}

/// Lowers the automatic timestep to what the stiffness and the damping of the bonds allow.
fn limit_timestep_for_bonds(
    comm: Res<CommResource>,
    mut atoms: ResMut<Atom>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Read<BondStore>)>,
    config: Res<BondConfig>,
    scheduler: Option<Res<SchedulerManager>>,
    limits: Option<ResMut<TimestepLimits>>,
) {
    let (Some(mut limits), Some(scheduler)) = (limits, scheduler) else {
        return;
    };
    let mut timestep = f64::INFINITY;
    particles.with(|(dem, store)| {
        for i in 0..atoms.nlocal() as usize {
            let radius = dem.radius[i];
            // The bond radius is at most this; a smaller partner has the tighter limit.
            let r_b = config.bond_radius_ratio * radius;
            let area = PI * r_b * r_b;
            let bending = 0.25 * area * r_b * r_b;
            let mass = dem.density[i] * 4.0 / 3.0 * PI * radius.powi(3);
            let inertia = 0.4 * mass * radius * radius;
            let stiffness = store.bonds[i].iter().map(|bond| {
                let beam = |modulus: Option<f64>, section: f64, direct: f64| {
                    modulus.map_or(direct, |modulus| modulus * section / bond.r0)
                };
                let (e, g) = (config.youngs_modulus, config.shear_modulus);
                let springs = [
                    beam(e, area, config.normal_stiffness),
                    beam(g, area, config.shear_stiffness),
                    beam(e, bending, config.bending_stiffness),
                    beam(g, 2.0 * bending, config.twist_stiffness),
                ];
                (springs, bond.r0)
            });
            let dampers = [
                config.normal_damping,
                config.shear_damping,
                config.bending_damping,
                config.twist_damping,
            ]
            .map(|damping| damping.unwrap_or(0.0));
            let damping = store.bonds[i].iter().map(|bond| (dampers, bond.r0));
            timestep = timestep
                .min(spring_timestep(bond_rate(stiffness, mass, inertia)))
                .min(0.4 / bond_rate(damping, mass, inertia));
        }
    });
    limits.limit(&comm, &mut atoms, scheduler.index, "bonds", timestep);
}

/// Refuses bonds without reverse communication, which returns bond forces from ghosts.
fn require_newton_for_bonds(
    particles: ParticlesWith<'_, Read<BondStore>>,
    neighbor: Option<Res<Neighbor>>,
    comm: Res<CommResource>,
) {
    let entries = particles.with(|store| store.bonds.iter().map(Vec::len).sum::<usize>());
    let bonds = comm.all_reduce_sum_f64(entries as f64) / 2.0;
    assert!(
        bonds == 0.0 || neighbor.is_none_or(|neighbor| neighbor.newton),
        "bonds need `newton = true` in [neighbor], but this run has {bonds} bonds and \
         `newton = false`, which would lose the bond force on particles that are bonded across \
         a rank boundary or a periodic face"
    );
}

/// Extends `Domain::ghost_cutoff` so bonded partners (and their 1-3
/// shared neighbours) remain visible as ghosts when atoms migrate across
/// MPI rank boundaries.
///
/// Without this, a bond spanning a rank boundary silently "disappears"
/// from the force loop: `bond_force` can't resolve the partner tag into a
/// local/ghost index, so the bond term is skipped and the atom drifts free.
///
/// Runs in `ScheduleSetupSet::PostSetup`, ordered **after**
/// `auto_bond_touching` / `load_bonds_from_file` (so bonds exist) and
/// **before** `neighbor_setup` (which locks `ghost_cutoff` into the bin
/// grid and border skin).
pub fn extend_ghost_cutoff_for_bonds(
    particles: ParticlesWith<'_, Optional<Read<BondStore>>>,
    bond_config: Res<BondConfig>,
    mut domain: ResMut<Domain>,
    comm: Res<CommResource>,
) {
    if bond_config.ghost_cutoff_multiplier <= 0.0 {
        return;
    }

    // Global max r0 across all ranks.
    let Some(local_max_r0) = particles.with(|bond_store| {
        let bond_store = bond_store?;
        let mut m = 0.0f64;
        for list in &bond_store.bonds {
            for b in list {
                if b.r0 > m {
                    m = b.r0;
                }
            }
        }
        Some(m)
    }) else {
        return;
    };
    // all_reduce_max via negated min (only min is in the CommBackend trait).
    let global_max_r0 = -comm.all_reduce_min_f64(-local_max_r0);
    if global_max_r0 <= 0.0 {
        return;
    }

    let required = global_max_r0 * bond_config.ghost_cutoff_multiplier;
    if required > domain.ghost_cutoff {
        let old = domain.ghost_cutoff;
        domain.ghost_cutoff = required;
        if comm.rank() == 0 {
            println!(
                "DemBond: extended ghost_cutoff {:.6} → {:.6} (max r₀ = {:.6} × multiplier {:.2})",
                old, required, global_max_r0, bond_config.ghost_cutoff_multiplier
            );
        }
    }
}

/// Seed [`BondHistoryStore`] entries for every bond that does not already
/// have one. Each new entry's failure thresholds are drawn from
/// [`BondBreakage::criterion`] via [`breakage::per_bond_uniform_samples`],
/// which uses the bond's tag pair plus `BondBreakage::seed` — **not** a
/// rank-local RNG. So MPI-decomposition order does not affect which
/// thresholds end up on which bond; the same physical bond gets the same
/// thresholds on every rank that ever sees it.
///
/// The atom's local index is read from [`Atom::tag`] so a bond's two tags
/// can be looked up without needing the global topology to be present on
/// the local rank.
pub fn init_bond_history(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Read<BondStore>, Write<BondHistoryStore>)>,
    breakage: Res<BondBreakage>,
) {
    particles.with(|(bonds, mut history)| {
        while history.history.len() < bonds.bonds.len() {
            history.history.push(Vec::new());
        }
        let nlocal = atoms.nlocal() as usize;
        for i in 0..bonds.bonds.len().min(nlocal) {
            let tag_a = atoms.tag[i];
            for bond in &bonds.bonds[i] {
                let has = history.history[i]
                    .iter()
                    .any(|h| h.partner_tag == bond.partner_tag);
                if !has {
                    // MPI-stable: same (tag pair, seed) → same `u` on every rank.
                    let u =
                        breakage::per_bond_uniform_samples(tag_a, bond.partner_tag, breakage.seed);
                    let thr = breakage.criterion.sample(bond.r0, u);
                    history.history[i].push(BondHistoryEntry {
                        partner_tag: bond.partner_tag,
                        delta_t: [0.0; 3],
                        delta_theta: [0.0; 3],
                        thresholds: thr.t,
                        theta_p_bend: [0.0; 3],
                        eps_p_axial: 0.0,
                        theta_max_bend: 0.0,
                        eps_max_axial: 0.0,
                        axis: [0.0; 3],
                    });
                }
            }
        }
    });
}

// ── Bond removal ────────────────────────────────────────────────────────────

/// Bonds to remove by hand; every rank may add any bond, whichever ranks hold its particles.
///
/// The next evaluation of [`bond_force`] removes them on all ranks, after the bond has acted once
/// more, and counts them as broken. Do not edit [`BondStore`] directly: other ranks would keep
/// their copy of the bond and go on suppressing contact.
#[derive(Default)]
pub struct BondRemovals {
    pairs: Vec<(u32, u32)>,
}

impl BondRemovals {
    /// Requests the removal of the bond between two particles; nothing happens without one.
    pub fn remove(&mut self, tag_a: u32, tag_b: u32) {
        self.pairs.push((tag_a, tag_b));
    }
}

/// What ended bonds in one force evaluation, on one rank or on all.
#[derive(Default)]
struct EndedBonds {
    /// Pairs whose bond failed or was removed by hand.
    broken: Vec<(u32, u32)>,
    /// Partners that a bonded particle of this rank does not see; on all ranks, those that no
    /// longer exist.
    gone: Vec<u32>,
}

impl EndedBonds {
    /// Combines the findings of all ranks.
    fn share(self, comm: Option<&CommResource>, atoms: &Atom) -> Self {
        let found = (self.broken.len() + self.gone.len()) as f64;
        let found = comm.map_or(found, |comm| comm.all_reduce_sum_f64(found));
        if found == 0.0 {
            return Self::default();
        }
        let gather = |rows: Vec<f64>| match comm {
            Some(comm) => gather_rows(comm, rows),
            None => rows,
        };
        let broken = self.broken.iter();
        let broken = gather(broken.flat_map(|&(a, b)| [a as f64, b as f64]).collect());
        let unseen = gather(self.gone.iter().map(|&tag| tag as f64).collect());
        let mut gone: HashSet<u32> = unseen.iter().map(|&tag| tag as u32).collect();
        if !gone.is_empty() {
            let local = atoms.tag[..atoms.nlocal() as usize].iter();
            let alive = local.filter(|tag| gone.contains(tag));
            for tag in gather(alive.map(|&tag| tag as f64).collect()) {
                gone.remove(&(tag as u32));
            }
        }
        EndedBonds {
            broken: broken
                .chunks_exact(2)
                .map(|pair| (pair[0] as u32, pair[1] as u32))
                .collect(),
            gone: gone.into_iter().collect(),
        }
    }

    /// Removes the bonds from local particles and ghosts; returns how many broken ones this rank
    /// owned.
    fn remove(
        &self,
        tags: &[u32],
        nlocal: usize,
        bonds: &mut BondStore,
        history: &mut BondHistoryStore,
    ) -> usize {
        let pair = |a: u32, b: u32| (a.min(b), a.max(b));
        let broken: HashSet<_> = self.broken.iter().map(|&(a, b)| pair(a, b)).collect();
        let gone: HashSet<_> = self.gone.iter().collect();
        let mut owned = 0;
        for (i, &tag) in tags.iter().enumerate() {
            let ended =
                |partner: u32| broken.contains(&pair(tag, partner)) || gone.contains(&partner);
            if let Some(list) = bonds.bonds.get_mut(i).filter(|list| !list.is_empty()) {
                let failed = |b: &&BondEntry| {
                    tag < b.partner_tag && broken.contains(&pair(tag, b.partner_tag))
                };
                if i < nlocal {
                    owned += list.iter().filter(failed).count();
                }
                list.retain(|b| !ended(b.partner_tag));
            }
            if let Some(list) = history.history.get_mut(i) {
                list.retain(|h| !ended(h.partner_tag));
            }
        }
        owned
    }
}

// ── Force system ────────────────────────────────────────────────────────────

/// Computes BPM bond forces and moments for all local atoms, and ends bonds on all ranks.
pub fn bond_force(
    mut atoms: ResMut<Atom>,
    particles: ParticlesWith<
        '_,
        (
            Write<DemAtom>,
            Write<BondHistoryStore>,
            Optional<Write<BondStore>>,
        ),
    >,
    bond_config: Res<BondConfig>,
    breakage: Res<BondBreakage>,
    plasticity: Res<BondPlasticity>,
    mut metrics: ResMut<BondMetrics>,
    mut virial: Option<ResMut<VirialStress>>,
    domain: Res<soil_core::Domain>,
    comm: Option<Res<CommResource>>,
    mut removals: Option<ResMut<BondRemovals>>,
) {
    let mut ended = EndedBonds::default();
    if let Some(removals) = &mut removals {
        ended.broken.append(&mut removals.pairs);
    }
    particles.with(|(mut dem, mut hist, bonds)| {
        let bonds = match bonds {
            Some(b) => b,
            None => return,
        };

        let pflags = domain.periodic_flags();
        let box_size = domain.size;
        // Triclinic (Lees–Edwards) tilt factors [xy, xz, yz]. When the box is
        // sheared, minimum-image must account for the tilt: wrapping a bond across
        // the y (gradient) seam also shifts x by `xy`. Ignoring it makes a
        // seam-spanning bond's separation drift with the accumulating tilt, which
        // injects a spurious, strain-growing force (energy blow-up under shear).
        let tilt = domain.tilt;
        let triclinic = domain.triclinic;

        let nlocal = atoms.nlocal() as usize;
        if bonds.bonds.len() < nlocal {
            return;
        }

        let ratio = bond_config.bond_radius_ratio;
        if ratio <= 0.0 {
            return;
        }

        // Material-mode (E, G) or direct stiffness fallback.
        let e_mod = bond_config.youngs_modulus;
        let g_mod = bond_config.shear_modulus;
        let k_n_direct = bond_config.normal_stiffness;
        let k_t_direct = bond_config.shear_stiffness;
        let k_tor_direct = bond_config.twist_stiffness;
        let k_bend_direct = bond_config.bending_stiffness;

        let beta_n = bond_config.beta_normal;
        let beta_t = bond_config.beta_shear;
        let beta_tor = bond_config.beta_twist;
        let beta_bend = bond_config.beta_bending;

        let dt = atoms.dt;

        // Always need DemAtom (radius, omega, torque, inv_inertia); always need history
        // for shear and rotation channels.

        // Tag → index lookup (local + ghost)
        let mut tag_to_index: HashMap<u32, usize> = HashMap::with_capacity(atoms.len());
        for idx in 0..atoms.len() {
            tag_to_index.insert(atoms.tag[idx], idx);
        }

        for i in 0..nlocal {
            for b_idx in 0..bonds.bonds[i].len() {
                let bond = &bonds.bonds[i][b_idx];
                let j = match tag_to_index.get(&bond.partner_tag) {
                    Some(&idx) => idx,
                    None => {
                        ended.gone.push(bond.partner_tag);
                        continue;
                    }
                };
                // Process each bond once: lower tag owns the computation.
                if atoms.tag[i] >= bond.partner_tag {
                    continue;
                }

                // Minimum-image distance on periodic axes. The tag_to_index
                // lookup above can resolve a partner to a ghost copy at a
                // wrap-image position when the same tag appears as both local
                // and ghost; using minimum-image normalises that so within-chain
                // bonds always see the short distance and wrap bonds always
                // see the wrapped distance regardless of which atom copy the
                // map happens to land on.
                let mut dxv = [
                    atoms.pos[j][0] as f64 - atoms.pos[i][0] as f64,
                    atoms.pos[j][1] as f64 - atoms.pos[i][1] as f64,
                    atoms.pos[j][2] as f64 - atoms.pos[i][2] as f64,
                ];
                if triclinic {
                    // Triclinic minimum image: map the separation into fractional
                    // (lamda) coordinates via H⁻¹ (H upper-triangular with the tilt
                    // factors), wrap each periodic component to nearest, map back.
                    // Tilt factors [xy, xz, yz] are lengths; the fractional λ are
                    // dimensionless. H·λ (matching Domain::from_lamda): dx = Lx·λx +
                    // xy·λy + xz·λz, dy = Ly·λy + yz·λz, dz = Lz·λz.
                    let [xy, xz, yz] = tilt;
                    let lz = if box_size[2] != 0.0 {
                        dxv[2] / box_size[2]
                    } else {
                        0.0
                    };
                    let ly = if box_size[1] != 0.0 {
                        (dxv[1] - yz * lz) / box_size[1]
                    } else {
                        0.0
                    };
                    let lx = if box_size[0] != 0.0 {
                        (dxv[0] - xy * ly - xz * lz) / box_size[0]
                    } else {
                        0.0
                    };
                    let mut lam = [lx, ly, lz];
                    for k in 0..3 {
                        if pflags[k] {
                            lam[k] -= lam[k].round();
                        }
                    }
                    dxv[0] = box_size[0] * lam[0] + xy * lam[1] + xz * lam[2];
                    dxv[1] = box_size[1] * lam[1] + yz * lam[2];
                    dxv[2] = box_size[2] * lam[2];
                } else {
                    for k in 0..3 {
                        if pflags[k] {
                            dxv[k] -= box_size[k] * (dxv[k] / box_size[k]).round();
                        }
                    }
                }
                let dx = dxv[0];
                let dy = dxv[1];
                let dz = dxv[2];
                let dist = (dx * dx + dy * dy + dz * dz).sqrt();
                if dist < 1e-20 {
                    continue;
                }
                let nhat = [dx / dist, dy / dist, dz / dist];

                // Bond geometry (cylindrical beam).
                let r_b = ratio * dem.radius[i].min(dem.radius[j]);
                let area = PI * r_b * r_b;
                let jpol = 0.5 * PI * r_b.powi(4); // polar 2nd moment of area
                let iben = 0.5 * jpol; // bending 2nd moment (½ J)
                let len = bond.r0;

                // Stiffnesses — material mode wins when E/G provided.
                let k_n = match e_mod {
                    Some(e) => e * area / len,
                    None => k_n_direct,
                };
                let k_t = match g_mod {
                    Some(g) => g * area / len,
                    None => k_t_direct,
                };
                let k_tor = match g_mod {
                    Some(g) => g * jpol / len,
                    None => k_tor_direct,
                };
                let k_bend = match e_mod {
                    Some(e) => e * iben / len,
                    None => k_bend_direct,
                };

                // Reduced mass / reduced MOI for damping.
                let m_i = atoms.mass[i] as f64;
                let m_j = atoms.mass[j] as f64;
                let m_red = if m_i + m_j > 0.0 {
                    m_i * m_j / (m_i + m_j)
                } else {
                    0.0
                };
                let moi_i = if dem.inv_inertia[i] > 0.0 {
                    1.0 / dem.inv_inertia[i]
                } else {
                    0.0
                };
                let moi_j = if dem.inv_inertia[j] > 0.0 {
                    1.0 / dem.inv_inertia[j]
                } else {
                    0.0
                };
                let moi_red = if moi_i + moi_j > 0.0 {
                    moi_i * moi_j / (moi_i + moi_j)
                } else {
                    0.0
                };

                // Damping: raw override if provided, else critical-damping formula.
                let gamma_n = bond_config
                    .normal_damping
                    .unwrap_or_else(|| 2.0 * beta_n * (m_red * k_n.max(0.0)).sqrt());
                let gamma_t = bond_config
                    .shear_damping
                    .unwrap_or_else(|| 2.0 * beta_t * (m_red * k_t.max(0.0)).sqrt());
                let gamma_tor = bond_config
                    .twist_damping
                    .unwrap_or_else(|| 2.0 * beta_tor * (moi_red * k_tor.max(0.0)).sqrt());
                let gamma_bend = bond_config
                    .bending_damping
                    .unwrap_or_else(|| 2.0 * beta_bend * (moi_red * k_bend.max(0.0)).sqrt());

                // Kinematics at contact mid-point (lever arm = L/2 n̂).
                let half_l = 0.5 * len;
                let r1 = [half_l * nhat[0], half_l * nhat[1], half_l * nhat[2]]; // from i → contact
                                                                                 // ω × r
                let w_i = dem.omega[i];
                let w_j = dem.omega[j];
                let v_i_c = [
                    atoms.vel[i][0] as f64 + w_i[1] * r1[2] - w_i[2] * r1[1],
                    atoms.vel[i][1] as f64 + w_i[2] * r1[0] - w_i[0] * r1[2],
                    atoms.vel[i][2] as f64 + w_i[0] * r1[1] - w_i[1] * r1[0],
                ];
                // r2 = -r1 for j → contact
                let v_j_c = [
                    atoms.vel[j][0] as f64 - (w_j[1] * r1[2] - w_j[2] * r1[1]),
                    atoms.vel[j][1] as f64 - (w_j[2] * r1[0] - w_j[0] * r1[2]),
                    atoms.vel[j][2] as f64 - (w_j[0] * r1[1] - w_j[1] * r1[0]),
                ];
                let v_rel = [
                    v_j_c[0] - v_i_c[0],
                    v_j_c[1] - v_i_c[1],
                    v_j_c[2] - v_i_c[2],
                ];
                let v_n_s = v_rel[0] * nhat[0] + v_rel[1] * nhat[1] + v_rel[2] * nhat[2];
                let v_n = [v_n_s * nhat[0], v_n_s * nhat[1], v_n_s * nhat[2]];
                let v_t = [v_rel[0] - v_n[0], v_rel[1] - v_n[1], v_rel[2] - v_n[2]];

                // Axial elongation (kinematic).
                let delta = dist - bond.r0;

                // ── Locate (or create) the history entry for this bond ──
                //
                // Defensive fallback: `init_bond_history` should have seeded every
                // entry (with sampled thresholds) at setup. If an entry is missing
                // here we create one with zero thresholds — which trips any
                // non-`Unbreakable` criterion immediately. That fail-loud behaviour
                // surfaces missed bond-creation paths instead of silently making
                // bonds unbreakable.
                while hist.history.len() <= i {
                    hist.history.push(Vec::new());
                }
                let h_idx = match hist.history[i]
                    .iter()
                    .position(|h| h.partner_tag == bond.partner_tag)
                {
                    Some(idx) => idx,
                    None => {
                        hist.history[i].push(BondHistoryEntry {
                            partner_tag: bond.partner_tag,
                            delta_t: [0.0; 3],
                            delta_theta: [0.0; 3],
                            thresholds: [0.0; 4],
                            theta_p_bend: [0.0; 3],
                            eps_p_axial: 0.0,
                            theta_max_bend: 0.0,
                            eps_max_axial: 0.0,
                            axis: [0.0; 3],
                        });
                        hist.history[i].len() - 1
                    }
                };

                // Normal force conservative part: elastic `K_n · δ` by default,
                // or piecewise-linear plasticity return-map on the axial channel
                // when configured. Damping `γ_n · v_n_s` is added on top.
                let (f_n_cons_mag, eps_p_axial_new, eps_max_axial_new) =
                    if let Some(axial_model) = plasticity.model.axial.as_ref() {
                        let eps_axial = if bond.r0 > 0.0 { delta / bond.r0 } else { 0.0 };
                        plasticity::update_axial(
                            eps_axial,
                            hist.history[i][h_idx].eps_p_axial,
                            hist.history[i][h_idx].eps_max_axial,
                            k_n,
                            bond.r0,
                            axial_model,
                        )
                    } else {
                        (
                            k_n * delta,
                            hist.history[i][h_idx].eps_p_axial,
                            hist.history[i][h_idx].eps_max_axial,
                        )
                    };
                hist.history[i][h_idx].eps_p_axial = eps_p_axial_new;
                hist.history[i][h_idx].eps_max_axial = eps_max_axial_new;
                let f_n_mag = f_n_cons_mag + gamma_n * v_n_s;
                let f_n = [f_n_mag * nhat[0], f_n_mag * nhat[1], f_n_mag * nhat[2]];

                // Turn the stored vectors with the bond.
                {
                    let h = &mut hist.history[i][h_idx];
                    if h.axis != [0.0; 3] {
                        let spin = 0.5 * dt * (dot(w_i, nhat) + dot(w_j, nhat));
                        let turn = BondRotation::new(h.axis, nhat, spin);
                        h.delta_t = turn.apply(h.delta_t);
                        h.delta_theta = turn.apply(h.delta_theta);
                        h.theta_p_bend = turn.apply(h.theta_p_bend);
                    }
                    h.axis = nhat;
                }

                // Shear: keep Δs ⊥ to n̂, then integrate.
                {
                    let h = &mut hist.history[i][h_idx];
                    let s_n =
                        h.delta_t[0] * nhat[0] + h.delta_t[1] * nhat[1] + h.delta_t[2] * nhat[2];
                    h.delta_t[0] -= s_n * nhat[0];
                    h.delta_t[1] -= s_n * nhat[1];
                    h.delta_t[2] -= s_n * nhat[2];
                    h.delta_t[0] += v_t[0] * dt;
                    h.delta_t[1] += v_t[1] * dt;
                    h.delta_t[2] += v_t[2] * dt;
                }
                let ds = hist.history[i][h_idx].delta_t;
                // Bond-internal shear force (same sign convention as Fortran:
                // grows with +Δs and +v_t). Applied as +f_t on atom i (lower tag)
                // and −f_t on atom j: when atom j slides below atom i, +Δs is
                // negative, so f_t points downward on atom i (pulls it toward
                // atom j) and upward on atom j (pulls it back into alignment).
                let f_t = [
                    k_t * ds[0] + gamma_t * v_t[0],
                    k_t * ds[1] + gamma_t * v_t[1],
                    k_t * ds[2] + gamma_t * v_t[2],
                ];

                // Rotation kinematics
                let w_rel = [w_j[0] - w_i[0], w_j[1] - w_i[1], w_j[2] - w_i[2]];
                let w_rel_n_s = w_rel[0] * nhat[0] + w_rel[1] * nhat[1] + w_rel[2] * nhat[2];
                let w_n = [
                    w_rel_n_s * nhat[0],
                    w_rel_n_s * nhat[1],
                    w_rel_n_s * nhat[2],
                ];
                let w_t = [w_rel[0] - w_n[0], w_rel[1] - w_n[1], w_rel[2] - w_n[2]];

                // Update Δθ and split into twist (along n̂) and bending (⊥ n̂) parts.
                {
                    let h = &mut hist.history[i][h_idx];
                    h.delta_theta[0] += w_rel[0] * dt;
                    h.delta_theta[1] += w_rel[1] * dt;
                    h.delta_theta[2] += w_rel[2] * dt;
                }
                let dth = hist.history[i][h_idx].delta_theta;
                let dth_n_s = dth[0] * nhat[0] + dth[1] * nhat[1] + dth[2] * nhat[2];
                let dth_twist = [dth_n_s * nhat[0], dth_n_s * nhat[1], dth_n_s * nhat[2]];
                let dth_bend = [
                    dth[0] - dth_twist[0],
                    dth[1] - dth_twist[1],
                    dth[2] - dth_twist[2],
                ];

                // Bond-internal twist and bending moments (positive sign: the
                // magnitudes grow with ω_rel and Δθ_rel). Applied as +m on atom i
                // (lower tag) and −m on atom j (higher tag), matching the Fortran
                // reference. This damps relative rotation: atom j receives a
                // torque −γ·ω_rel that opposes its rotation, while atom i receives
                // +γ·ω_rel that accelerates it toward the same rotation — in both
                // cases reducing the *relative* angular velocity.
                let m_tor = [
                    k_tor * dth_twist[0] + gamma_tor * w_n[0],
                    k_tor * dth_twist[1] + gamma_tor * w_n[1],
                    k_tor * dth_twist[2] + gamma_tor * w_n[2],
                ];
                // Bending: conservative part is elastic by default, or follows
                // the configured plasticity return-map (Guo / piecewise) when
                // bending plasticity is configured. Damping is added on top.
                let (m_bend_cons, theta_p_bend_new, theta_max_bend_new) =
                    if let Some(bending_model) = plasticity.model.bending.as_ref() {
                        plasticity::update_bending(
                            dth_bend,
                            hist.history[i][h_idx].theta_p_bend,
                            hist.history[i][h_idx].theta_max_bend,
                            k_bend,
                            bending_model,
                            r_b,
                            bond.r0,
                        )
                    } else {
                        let m_elastic = [
                            k_bend * dth_bend[0],
                            k_bend * dth_bend[1],
                            k_bend * dth_bend[2],
                        ];
                        (
                            m_elastic,
                            hist.history[i][h_idx].theta_p_bend,
                            hist.history[i][h_idx].theta_max_bend,
                        )
                    };
                hist.history[i][h_idx].theta_p_bend = theta_p_bend_new;
                hist.history[i][h_idx].theta_max_bend = theta_max_bend_new;
                let m_bend = [
                    m_bend_cons[0] + gamma_bend * w_t[0],
                    m_bend_cons[1] + gamma_bend * w_t[1],
                    m_bend_cons[2] + gamma_bend * w_t[2],
                ];

                // Breakage: build the geom/loads/kinematics snapshots and ask the
                // active criterion whether this bond has failed.
                let m_bend_mag =
                    (m_bend[0] * m_bend[0] + m_bend[1] * m_bend[1] + m_bend[2] * m_bend[2]).sqrt();
                let m_tor_mag =
                    (m_tor[0] * m_tor[0] + m_tor[1] * m_tor[1] + m_tor[2] * m_tor[2]).sqrt();
                let f_t_mag = (f_t[0] * f_t[0] + f_t[1] * f_t[1] + f_t[2] * f_t[2]).sqrt();
                let ds_mag = (ds[0] * ds[0] + ds[1] * ds[1] + ds[2] * ds[2]).sqrt();
                let dth_bend_mag = (dth_bend[0] * dth_bend[0]
                    + dth_bend[1] * dth_bend[1]
                    + dth_bend[2] * dth_bend[2])
                    .sqrt();
                let l_now = dist.max(f64::MIN_POSITIVE);
                let geom = breakage::BondGeom {
                    r_b,
                    area,
                    iben,
                    jpol,
                    l0: bond.r0,
                };
                let loads = breakage::BondLoads {
                    f_n: f_n_mag,
                    f_t_mag,
                    m_bend_mag,
                    m_tor_mag,
                };
                let kin = breakage::BondKinematics {
                    eps_axial: delta / bond.r0,
                    gamma_shear: ds_mag / l_now,
                    kappa_bend: dth_bend_mag / l_now,
                    kappa_tor: dth_n_s.abs() / l_now,
                };
                let thr = breakage::BondThresholds {
                    t: hist.history[i][h_idx].thresholds,
                };
                if breakage
                    .criterion
                    .check(&geom, &loads, &kin, &thr)
                    .is_some()
                {
                    ended.broken.push((atoms.tag[i], bond.partner_tag));
                    continue;
                }

                // ── Apply forces ──
                let f_total = [f_n[0] + f_t[0], f_n[1] + f_t[1], f_n[2] + f_t[2]];
                atoms.force[i][0] += f_total[0] as soil_core::Accum;
                atoms.force[i][1] += f_total[1] as soil_core::Accum;
                atoms.force[i][2] += f_total[2] as soil_core::Accum;
                atoms.force[j][0] -= f_total[0] as soil_core::Accum;
                atoms.force[j][1] -= f_total[1] as soil_core::Accum;
                atoms.force[j][2] -= f_total[2] as soil_core::Accum;

                if let Some(ref mut v) = virial {
                    if v.active {
                        v.add_pair(dx, dy, dz, f_total[0], f_total[1], f_total[2]);
                    }
                }

                // Torque from shear at lever arm (both particles get r1 × f_t).
                let tau_shear = [
                    r1[1] * f_t[2] - r1[2] * f_t[1],
                    r1[2] * f_t[0] - r1[0] * f_t[2],
                    r1[0] * f_t[1] - r1[1] * f_t[0],
                ];

                // Total torque: +M on i, −M on j; shear torque same sign on both.
                let m_total = [
                    m_tor[0] + m_bend[0],
                    m_tor[1] + m_bend[1],
                    m_tor[2] + m_bend[2],
                ];
                dem.torque[i][0] += tau_shear[0] + m_total[0];
                dem.torque[i][1] += tau_shear[1] + m_total[1];
                dem.torque[i][2] += tau_shear[2] + m_total[2];
                dem.torque[j][0] += tau_shear[0] - m_total[0];
                dem.torque[j][1] += tau_shear[1] - m_total[1];
                dem.torque[j][2] += tau_shear[2] - m_total[2];

                metrics.strain_sum += delta / bond.r0;
                metrics.bond_count += 1;
            }
        }
    });

    // Every rank takes part, because each may hold particles or ghosts of a bond that ended.
    let unseen = ended.gone.clone();
    let ended = ended.share(comm.as_deref(), &atoms);
    let alive = unseen.iter().filter(|tag| !ended.gone.contains(tag));
    metrics.missing_partner_skips += alive.count();
    if ended.broken.is_empty() && ended.gone.is_empty() {
        return;
    }
    particles.with(|(_, mut history, bonds)| {
        if let Some(mut bonds) = bonds {
            let nlocal = atoms.nlocal() as usize;
            let broken = ended.remove(&atoms.tag, nlocal, &mut bonds, &mut history);
            metrics.bonds_broken_this_step += broken;
            metrics.total_bonds_broken += broken;
        }
    });
}

/// Reset per-step bond metrics to zero before the force computation pass.
pub fn zero_bond_metrics(mut metrics: ResMut<BondMetrics>) {
    metrics.strain_sum = 0.0;
    metrics.bond_count = 0;
    metrics.bonds_broken_this_step = 0;
    metrics.missing_partner_skips = 0;
}

/// Write bond metrics to thermo output after force computation.
///
/// Also emits a one-shot rank-0 warning if any bond this step could not find
/// its partner (ghost_cutoff too small to span the rank boundary).
pub fn output_bond_metrics(
    mut metrics: ResMut<BondMetrics>,
    comm: Res<CommResource>,
    mut thermo: Option<ResMut<Thermo>>,
) {
    let strain_sum = comm.all_reduce_sum_f64(metrics.strain_sum);
    let bond_count = comm.all_reduce_sum_f64(metrics.bond_count as f64);
    let missing_global = comm.all_reduce_sum_f64(metrics.missing_partner_skips as f64);
    let bonds_broken = metrics.global_bonds_broken(&comm) as f64;

    if missing_global > 0.0 && !metrics.warned_missing_partner && comm.rank() == 0 {
        eprintln!(
            "WARNING: DemBond skipped {} bond(s) this step because the partner \
             was not present as a local/ghost atom on the owning rank. \
             Ghost cutoff is too small to span a bond across a rank boundary. \
             Increase [bonds].ghost_cutoff_multiplier (default 2.5) or reduce \
             MPI decomposition along the bonded direction.",
            missing_global as usize
        );
        metrics.warned_missing_partner = true;
    }

    if let Some(ref mut thermo) = thermo {
        if bond_count > 0.0 {
            thermo.set("bond_strain", strain_sum / bond_count);
        } else {
            thermo.set("bond_strain", 0.0);
        }
        thermo.set("bonds_broken", bonds_broken);
        thermo.set("bond_missing", missing_global);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use dirt_atom::DemAtom;
    use dirt_test_utils::{make_atoms, push_dem_test_atom, ParticleFixture, ParticleSpec};
    use soil_core::{
        toml, Atom, AtomDataRegistry, BondEntry, BondStore, CommResource, SingleProcessComm,
    };

    fn make_bond_config() -> BondConfig {
        BondConfig {
            normal_stiffness: 1e7,
            ..BondConfig::default()
        }
    }

    /// Bonds of each particle after a restart from a pair whose first particle holds `ends` bonds.
    fn bonds_after_restart(ends: usize) -> Vec<usize> {
        let mut app = build_pair_app_with(0.001, 0.002, make_bond_config(), [0.0; 3], [0.0; 3]);
        let store = |app: &App, change: &dyn Fn(&mut BondStore)| {
            let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
            let mut store = registry.expect_mut::<BondStore>("test");
            change(&mut store);
            store.bonds.iter().map(Vec::len).collect()
        };
        let _: Vec<usize> = store(&app, &|store| store.bonds[0].truncate(ends));
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(RestartConfig {
            read: true,
            ..Default::default()
        });
        app.add_setup_system(drop_one_sided_bonds, ScheduleSetupSet::PostSetup);
        app.prepare();
        store(&app, &|_| {})
    }

    #[test]
    fn a_checkpointed_bond_with_one_end_is_removed() {
        assert_eq!(bonds_after_restart(1), [1, 1], "a whole bond stays");
        assert_eq!(bonds_after_restart(0), [0, 0]);
    }

    /// Build a 2-atom pair simulation app. `vel1`/`omega1` apply to atom index 1.
    fn build_pair_app_with(
        radius: f64,
        sep: f64,
        cfg: BondConfig,
        vel1: [f64; 3],
        omega1: [f64; 3],
    ) -> App {
        let mut fixture = ParticleFixture::pair(
            ParticleSpec::new(1, [0.0, 0.0, 0.0], radius),
            ParticleSpec::new(2, [sep, 0.0, 0.0], radius),
        )
        .with_timestep(1e-6)
        .build();
        let atom = &mut fixture.atom;
        atom.vel[1] = vel1.map(|v| v as soil_core::Real);
        fixture
            .registry
            .expect_mut::<DemAtom>("build_pair_app_with")
            .omega[1] = omega1;

        let mut bond_store = BondStore::new();
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 2,
            bond_type: 0,
            r0: 0.002,
        }]);
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 1,
            bond_type: 0,
            r0: 0.002,
        }]);

        // History starts empty — `init_bond_history` will seed it with
        // per-bond thresholds sampled from the active criterion at setup.
        let history = BondHistoryStore::new();

        let atom_count = bond_store.len();
        assert_eq!(atom_count, atom.len());
        fixture.register_atom_data(bond_store);
        fixture.register_atom_data(history);

        let mut domain = soil_core::Domain::new();
        domain.size = [10.0, 10.0, 10.0];

        let mut app = fixture.into_app();
        app.add_resource(cfg);
        app.add_resource(BondMetrics::default());
        app.add_resource(BondBreakage::default());
        app.add_resource(BondPlasticity::default());
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(Thermo::new());
        app.add_resource(domain);
        app.add_setup_system(
            init_breakage.label(BOND_BREAKAGE_INIT),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            init_plasticity.label(BOND_PLASTICITY_INIT),
            ScheduleSetupSet::PostSetup,
        );
        app.add_setup_system(
            init_bond_history.after(BOND_BREAKAGE_INIT),
            ScheduleSetupSet::PostSetup,
        );
        app.add_update_system(bond_force, ParticleSimScheduleSet::Force);
        app.organize_systems();
        // `app.run()` only steps the update loop; we need to run setup
        // explicitly here so `init_breakage` and `init_bond_history` seed
        // per-bond thresholds before bond_force fires.
        app.setup();
        app
    }

    fn build_pair_app(radius: f64, sep: f64, cfg: BondConfig) -> App {
        build_pair_app_with(radius, sep, cfg, [0.0; 3], [0.0; 3])
    }

    // ── Config robustness: friendly errors instead of panics ────────────────

    /// Split a data-file body into owned lines the way the loader does.
    fn lines_of(body: &str) -> Vec<String> {
        body.lines().map(|s| s.to_string()).collect()
    }

    #[test]
    fn parse_bonds_section_well_formed_ok() {
        let body = "\
LAMMPS data file

Bonds

1 1 10 11
2 1 11 12
";
        let parsed = parse_bonds_section(&lines_of(body))
            .expect("well-formed Bonds section should parse")
            .expect("a Bonds section is present");
        assert_eq!(parsed.len(), 2);
        assert_eq!(
            parsed[0],
            RawBond {
                bond_type: 1,
                tag1: 10,
                tag2: 11
            }
        );
        assert_eq!(
            parsed[1],
            RawBond {
                bond_type: 1,
                tag1: 11,
                tag2: 12
            }
        );
    }

    #[test]
    fn parse_bonds_section_no_section_is_ok_none() {
        // A valid file that simply has no explicit bonds is NOT an error.
        let body = "LAMMPS data file\n\nMasses\n\n1 1.0\n";
        let parsed = parse_bonds_section(&lines_of(body))
            .expect("absence of a Bonds section is not an error");
        assert!(parsed.is_none(), "expected Ok(None), got {:?}", parsed);
    }

    /// Acceptance test: at least three distinct malformed configs must each
    /// yield a **descriptive Err naming the offending section/key** — and none
    /// may panic. The closure below would unwind the test on any panic, so a
    /// green run also proves the parse path no longer panics on bad input.
    #[test]
    fn malformed_configs_yield_descriptive_errors_not_panics() {
        struct Case {
            name: &'static str,
            body: &'static str,
            // Substrings the descriptive message MUST contain.
            must_mention: &'static [&'static str],
        }

        let cases = [
            // (1) Unparseable Bonds section: atom tag-1 is not an integer.
            Case {
                name: "non-numeric tag1",
                body: "Bonds\n\n1 1 abc 11\n",
                must_mention: &["Bonds section", "line", "tag1", "abc"],
            },
            // (2) Unparseable Bonds section: atom tag-2 is not an integer.
            Case {
                name: "non-numeric tag2",
                body: "Bonds\n\n1 1 10 xY\n",
                must_mention: &["Bonds section", "line", "tag2", "xY"],
            },
            // (3) Missing required key/column: a Bonds line with only 3 fields.
            Case {
                name: "missing required column",
                body: "Bonds\n\n1 1 10\n",
                must_mention: &["Bonds section", "line", "4 columns"],
            },
            // (4) Unsupported file format named in the config.
            Case {
                name: "unsupported format",
                body: "",
                must_mention: &["BondConfig", "unsupported", "format"],
            },
        ];

        let mut descriptive = 0usize;
        for case in &cases {
            // Route each case through the real parse entry points. Catch any
            // panic so that a regression to `.expect()` fails loudly here
            // rather than aborting the whole test binary.
            let result = std::panic::catch_unwind(|| {
                if case.name == "unsupported format" {
                    read_and_parse_bonds("/nonexistent.data", "gsd_hoomd")
                } else {
                    parse_bonds_section(&lines_of(case.body))
                }
            });

            let outcome = result.unwrap_or_else(|_| {
                panic!("case '{}' PANICKED — parse path must not panic", case.name)
            });

            let err = match outcome {
                Err(e) => e,
                Ok(other) => panic!("case '{}' should be an Err, got Ok({:?})", case.name, other),
            };

            let msg = err.to_string();
            for needle in case.must_mention {
                assert!(
                    msg.contains(needle),
                    "case '{}' error message {:?} should mention {:?}",
                    case.name,
                    msg,
                    needle
                );
            }
            descriptive += 1;
        }

        assert!(
            descriptive >= 3,
            "expected >=3 malformed configs to yield descriptive errors, got {}",
            descriptive
        );
    }

    #[test]
    fn bonds_missing_field_error_reports_line_and_count() {
        // Line 3 (1-based) is the offending short line.
        let body = "Bonds\n\n7 2\n";
        let err = parse_bonds_section(&lines_of(body)).unwrap_err();
        match err {
            BondConfigError::BondsMissingField { line, found, .. } => {
                assert_eq!(line, 3);
                assert_eq!(found, 2);
            }
            other => panic!("expected BondsMissingField, got {:?}", other),
        }
    }

    #[test]
    fn bonds_field_parse_error_reports_field_and_line() {
        let body = "Bonds\n\n1 1 10 NaN\n";
        let err = parse_bonds_section(&lines_of(body)).unwrap_err();
        match err {
            BondConfigError::BondsFieldParse { line, field, value } => {
                assert_eq!(line, 3);
                assert_eq!(field, "tag2");
                assert_eq!(value, "NaN");
            }
            other => panic!("expected BondsFieldParse, got {:?}", other),
        }
    }

    #[test]
    fn auto_bond_creates_symmetric_bonds() {
        let mut app = App::new();
        let mut atom = Atom::new();
        let mut dem = DemAtom::new();
        let radius = 0.001;
        push_dem_test_atom(&mut atom, &mut dem, 1, [0.0, 0.0, 0.0], radius);
        push_dem_test_atom(&mut atom, &mut dem, 2, [0.002, 0.0, 0.0], radius);
        // SAFETY: core and DEM rows have matching length 2 in this test fixture.
        unsafe { atom.set_layout_unchecked(2, 0, 2) };

        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(dem, &atom).unwrap();
        registry
            .register_for_atoms(BondStore::new(), &atom)
            .unwrap();
        registry
            .register_for_atoms(BondHistoryStore::new(), &atom)
            .unwrap();

        let mut domain = soil_core::Domain::new();
        domain.size = [10.0, 10.0, 10.0];

        app.add_resource(atom);
        app.add_resource(registry);
        app.add_resource(BondConfig {
            auto_bond: true,
            ..make_bond_config()
        });
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(SchedulerManager::default());
        app.add_resource(domain);
        app.add_setup_system(auto_bond_touching, ScheduleSetupSet::PostSetup);
        app.organize_systems();
        app.setup();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let bonds = registry.expect::<BondStore>("test");
        assert_eq!(bonds.bonds[0].len(), 1);
        assert_eq!(bonds.bonds[1].len(), 1);
        assert_eq!(bonds.bonds[0][0].partner_tag, 2);
        assert_eq!(bonds.bonds[1][0].partner_tag, 1);
    }

    #[test]
    fn auto_bond_skips_separated_atoms() {
        let mut app = App::new();
        let mut atom = Atom::new();
        let mut dem = DemAtom::new();
        let radius = 0.001;
        push_dem_test_atom(&mut atom, &mut dem, 1, [0.0, 0.0, 0.0], radius);
        push_dem_test_atom(&mut atom, &mut dem, 2, [0.01, 0.0, 0.0], radius);
        // SAFETY: core and DEM rows have matching length 2 in this test fixture.
        unsafe { atom.set_layout_unchecked(2, 0, 2) };

        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(dem, &atom).unwrap();
        registry
            .register_for_atoms(BondStore::new(), &atom)
            .unwrap();
        registry
            .register_for_atoms(BondHistoryStore::new(), &atom)
            .unwrap();

        let mut domain = soil_core::Domain::new();
        domain.size = [10.0, 10.0, 10.0];

        app.add_resource(atom);
        app.add_resource(registry);
        app.add_resource(BondConfig {
            auto_bond: true,
            ..make_bond_config()
        });
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_resource(SchedulerManager::default());
        app.add_resource(domain);
        app.add_setup_system(auto_bond_touching, ScheduleSetupSet::PostSetup);
        app.organize_systems();
        app.setup();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let bonds = registry.expect::<BondStore>("test");
        assert_eq!(bonds.bonds[0].len(), 0);
        assert_eq!(bonds.bonds[1].len(), 0);
    }

    #[test]
    fn bond_force_attracts_stretched_pair() {
        let app = build_pair_app(0.001, 0.0025, make_bond_config());
        let mut app = app;
        app.run();
        let atom = app.get_resource_ref::<Atom>().unwrap();
        assert!(atom.force[0][0] > 0.0, "stretched bond attracts atom 0");
        assert!(atom.force[1][0] < 0.0, "stretched bond attracts atom 1");
        assert!((atom.force[0][0] + atom.force[1][0]).abs() < 1e-6);
    }

    #[test]
    fn bond_force_repels_compressed_pair() {
        let mut app = build_pair_app(0.001, 0.0015, make_bond_config());
        app.run();
        let atom = app.get_resource_ref::<Atom>().unwrap();
        assert!(atom.force[0][0] < 0.0, "compressed bond repels atom 0");
        assert!(atom.force[1][0] > 0.0, "compressed bond repels atom 1");
    }

    #[test]
    fn bond_force_zero_at_equilibrium() {
        let mut app = build_pair_app(0.001, 0.002, make_bond_config());
        app.run();
        let atom = app.get_resource_ref::<Atom>().unwrap();
        assert!(atom.force[0][0].abs() < 1e-10);
        assert!(atom.force[1][0].abs() < 1e-10);
    }

    #[test]
    fn tangential_bond_force_perpendicular() {
        let cfg = BondConfig {
            shear_stiffness: 5e6,
            ..make_bond_config()
        };
        let mut app = build_pair_app_with(0.001, 0.002, cfg, [0.0, 0.1, 0.0], [0.0; 3]);
        app.run();
        let atom = app.get_resource_ref::<Atom>().unwrap();
        assert!(atom.force[0][1].abs() > 0.0, "tangential force on atom 0");
        assert!(
            (atom.force[0][1] + atom.force[1][1]).abs() < 1e-6,
            "Newton's 3rd law for tangential"
        );
    }

    #[test]
    fn twist_moment_opposes_relative_twist() {
        // Relative ω along bond axis (x) should give a twist moment along x only.
        let cfg = BondConfig {
            twist_stiffness: 1e4,
            ..make_bond_config()
        };
        let mut app = build_pair_app_with(0.001, 0.002, cfg, [0.0; 3], [100.0, 0.0, 0.0]);
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let dem = registry.expect::<DemAtom>("test");
        // Atom 1 has +ω_x; the bond opposes its relative rotation by applying
        // a −x torque on atom 1 (slow it down) and a +x torque on atom 0
        // (speed it up in the same direction → damps *relative* rotation).
        assert!(
            dem.torque[1][0] < 0.0,
            "twist on atom 1 opposes +ω_x, got {}",
            dem.torque[1][0]
        );
        assert!(
            dem.torque[0][0] > 0.0,
            "twist on atom 0 is opposite of atom 1"
        );
        // y/z components should be ~0 for pure twist
        assert!(dem.torque[0][1].abs() < 1e-10);
        assert!(dem.torque[0][2].abs() < 1e-10);
    }

    #[test]
    fn bending_moment_opposes_relative_bending() {
        // Relative ω perpendicular to bond axis is pure bending.
        let cfg = BondConfig {
            bending_stiffness: 1e4,
            ..make_bond_config()
        };
        let mut app = build_pair_app_with(0.001, 0.002, cfg, [0.0; 3], [0.0, 100.0, 0.0]);
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let dem = registry.expect::<DemAtom>("test");
        // Atom 1 has +ω_y (perpendicular to bond axis = bending).
        // Atom 1 gets a −y torque opposing its rotation; atom 0 gets +y
        // to rotate in sync, damping the relative rotation.
        assert!(
            dem.torque[1][1] < 0.0,
            "bending on atom 1 opposes +ω_y, got {}",
            dem.torque[1][1]
        );
        assert!(
            dem.torque[0][1] > 0.0,
            "bending on atom 0 is opposite of atom 1"
        );
        // No twist moment for pure perpendicular ω
        assert!(dem.torque[0][0].abs() < 1e-10);
    }

    #[test]
    fn twist_and_bending_are_independent() {
        // Supplying only twist_stiffness with perpendicular ω should give zero moment.
        let cfg = BondConfig {
            twist_stiffness: 1e4,
            ..make_bond_config()
        };
        let mut app = build_pair_app_with(0.001, 0.002, cfg, [0.0; 3], [0.0, 100.0, 0.0]);
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let dem = registry.expect::<DemAtom>("test");
        assert!(
            dem.torque[0][1].abs() < 1e-10,
            "perpendicular ω must produce no moment when only twist_stiffness is set"
        );
    }

    #[test]
    fn material_mode_derives_normal_stiffness_from_e_a_over_l() {
        // With E = 1 GPa, r_b = R = 0.001, L = r0 = 0.002 → K_n = E·A/L = 1e9·π·1e-6/2e-3 = π/2 · 1e6
        // Stretch by 1e-5 → force should be K_n · 1e-5.
        let e = 1e9;
        let cfg = BondConfig {
            youngs_modulus: Some(e),
            bond_radius_ratio: 1.0,
            ..BondConfig::default()
        };
        let r = 0.001;
        let l = 0.002;
        let delta = 1e-5;
        let mut app = build_pair_app(r, l + delta, cfg);
        app.run();

        let atom = app.get_resource_ref::<Atom>().unwrap();
        let expected_k_n = e * PI * r * r / l;
        let expected_force = expected_k_n * delta;
        assert!(
            (atom.force[0][0] - expected_force).abs() / expected_force < 1e-6,
            "F_n got {}, expected {}",
            atom.force[0][0],
            expected_force
        );
    }

    fn combined_stress_break(value_tensile: f64, value_shear: Option<f64>) -> BreakageConfig {
        BreakageConfig::CombinedStress {
            tensile: breakage::ThresholdDistribution::Constant {
                value: value_tensile,
            },
            shear: value_shear.map(|v| breakage::ThresholdDistribution::Constant { value: v }),
        }
    }

    #[test]
    fn bond_breaks_on_tensile_stress() {
        // Large stretch + moderate σ_max → should break.
        let cfg = BondConfig {
            normal_stiffness: 1e10, // huge → easy to exceed σ_max
            breakage: Some(combined_stress_break(1e5, None)),
            ..BondConfig::default()
        };
        let mut app = build_pair_app(0.001, 0.003, cfg); // 50% stretch
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let bonds = registry.expect::<BondStore>("test");
        assert_eq!(
            bonds.bonds[0].len(),
            0,
            "bond should break on tensile stress"
        );
        assert_eq!(bonds.bonds[1].len(), 0);

        let metrics = app.get_resource_ref::<BondMetrics>().unwrap();
        assert_eq!(metrics.total_bonds_broken, 1);
    }

    #[test]
    fn bond_no_break_below_tensile_stress() {
        let cfg = BondConfig {
            normal_stiffness: 1e7,                             // modest stiffness
            breakage: Some(combined_stress_break(1e12, None)), // huge → never breaks
            ..BondConfig::default()
        };
        let mut app = build_pair_app(0.001, 0.0021, cfg); // 5% stretch
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let bonds = registry.expect::<BondStore>("test");
        assert_eq!(bonds.bonds[0].len(), 1);
    }

    #[test]
    fn bond_breaks_on_shear_stress() {
        // Large tangential velocity integrated one step → large Δs → large F_t → large τ.
        let cfg = BondConfig {
            shear_stiffness: 1e10,
            breakage: Some(combined_stress_break(f64::INFINITY, Some(1e5))),
            ..BondConfig::default()
        };
        let mut app = build_pair_app_with(0.001, 0.002, cfg, [0.0, 100.0, 0.0], [0.0; 3]);
        app.run();

        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let bonds = registry.expect::<BondStore>("test");
        assert_eq!(bonds.bonds[0].len(), 0, "bond should break on shear stress");
    }

    #[test]
    fn bond_history_pack_unpack_round_trip() {
        let mut store = BondHistoryStore::new();
        store.history.push(vec![
            BondHistoryEntry {
                partner_tag: 5,
                delta_t: [0.1, 0.2, 0.3],
                delta_theta: [0.4, 0.5, 0.6],
                thresholds: [7.0, 8.0, 9.0, 10.0],
                theta_p_bend: [0.15, 0.25, 0.35],
                eps_p_axial: 0.0125,
                theta_max_bend: 0.42,
                eps_max_axial: 0.018,
                axis: [0.6, 0.0, 0.8],
            },
            BondHistoryEntry {
                partner_tag: 10,
                delta_t: [1.0, 2.0, 3.0],
                delta_theta: [4.0, 5.0, 6.0],
                thresholds: [11.0, 12.0, 13.0, 14.0],
                theta_p_bend: [1.5, 2.5, 3.5],
                eps_p_axial: -0.005,
                theta_max_bend: 3.7,
                eps_max_axial: 0.05,
                axis: [0.0, 1.0, 0.0],
            },
        ]);

        let mut buf = Vec::new();
        store.pack(0, &mut buf);
        assert_eq!(buf.len(), 1 + 20 * 2);

        let mut store2 = BondHistoryStore::new();
        // The fixture owns both the encoded record and the empty destination.
        let consumed = unsafe { store2.unpack(&buf) };
        assert_eq!(consumed, buf.len());
        assert_eq!(store2.history[0].len(), 2);
        assert_eq!(store2.history[0][0].partner_tag, 5);
        assert!((store2.history[0][0].delta_t[0] - 0.1).abs() < 1e-15);
        assert!((store2.history[0][1].delta_theta[2] - 6.0).abs() < 1e-15);
        assert!((store2.history[0][0].thresholds[3] - 10.0).abs() < 1e-15);
        assert!((store2.history[0][1].thresholds[0] - 11.0).abs() < 1e-15);
        assert!((store2.history[0][0].theta_p_bend[2] - 0.35).abs() < 1e-15);
        assert!((store2.history[0][1].theta_p_bend[0] - 1.5).abs() < 1e-15);
        assert!((store2.history[0][0].eps_p_axial - 0.0125).abs() < 1e-15);
        assert!((store2.history[0][1].eps_p_axial - (-0.005)).abs() < 1e-15);
        assert!((store2.history[0][0].theta_max_bend - 0.42).abs() < 1e-15);
        assert!((store2.history[0][1].eps_max_axial - 0.05).abs() < 1e-15);
        assert_eq!(store2.history[0][0].axis, [0.6, 0.0, 0.8]);
    }

    #[test]
    fn bond_history_reads_checkpoints_without_an_axis() {
        let mut buf = vec![2.0];
        for tag in [5.0, 10.0] {
            buf.push(tag);
            buf.extend((1..17).map(|v| v as f64));
        }
        let mut store = BondHistoryStore::new();
        // SAFETY: the store is standalone and owns no matching core rows.
        let consumed = unsafe { store.unpack(&buf) };
        assert_eq!(consumed, buf.len());
        let second = &store.history[0][1];
        assert_eq!((second.partner_tag, second.eps_max_axial), (10, 16.0));
        assert_eq!(second.axis, [0.0; 3]);
    }

    /// Packs a row without bonds and reads it into a new store.
    fn round_trip(request: Option<BondRequest>) -> Option<BondRequest> {
        let mut store = BondHistoryStore::new();
        store.history.push(Vec::new());
        store.request = request;
        let mut buf = Vec::new();
        store.pack(0, &mut buf);
        let mut read = BondHistoryStore::new();
        // SAFETY: the store is standalone and owns no matching core rows.
        assert_eq!(unsafe { read.unpack(&buf) }, 1);
        assert!(read.history[0].is_empty());
        read.request
    }

    #[test]
    fn rows_without_bonds_record_whether_bonds_were_asked_for() {
        for request in BondRequest::ALL {
            assert_eq!(round_trip(Some(request)), Some(request));
        }
        assert_eq!(round_trip(None), Some(BondRequest::Unknown));
    }

    #[test]
    fn older_checkpoint_rows_are_recognized() {
        let mut bonded = vec![1.0, 5.0];
        bonded.extend([0.0; 16]);
        for (row, expected) in [
            (vec![0.0], BondRequest::Unknown),
            (vec![-0.0], BondRequest::Unknown),
            (bonded, BondRequest::Made),
        ] {
            let mut store = BondHistoryStore::new();
            // SAFETY: the store is standalone and owns no matching core rows.
            assert_eq!(unsafe { store.unpack(&row) }, row.len());
            assert_eq!(store.request, Some(expected));
        }
    }

    #[test]
    fn a_restart_creates_bonds_only_if_none_were_ever_asked_for() {
        assert!(refuse_bond_creation(None, 0.0).is_none());
        assert!(refuse_bond_creation(Some(BondRequest::Never), 0.0).is_none());
        for (saved, bonds, reason) in [
            (BondRequest::Made, 3.0, "kept the 3 bonds"),
            (BondRequest::Unknown, 3.0, "kept the 3 bonds"),
            (BondRequest::Made, 0.0, "not created again"),
            (BondRequest::Unknown, 0.0, "too old to tell"),
        ] {
            let refusal = refuse_bond_creation(Some(saved), bonds).unwrap();
            assert!(refusal.contains(reason), "{refusal}");
        }
    }

    #[test]
    fn bond_config_deserialization() {
        let toml_str = r#"
youngs_modulus = 1e9
shear_modulus  = 4e8
bond_radius_ratio = 0.8
beta_normal  = 0.05
beta_shear   = 0.05
beta_twist   = 0.05
beta_bending = 0.05
seed = 42

[breakage]
kind    = "combined_stress"
tensile = { kind = "constant", value = 5.0e7 }
shear   = { kind = "constant", value = 3.0e7 }
"#;
        let cfg: BondConfig = toml::from_str(toml_str).unwrap();
        assert_eq!(cfg.youngs_modulus, Some(1e9));
        assert_eq!(cfg.shear_modulus, Some(4e8));
        assert!((cfg.bond_radius_ratio - 0.8).abs() < 1e-12);
        assert_eq!(cfg.beta_normal, 0.05);
        assert_eq!(cfg.seed, 42);
        assert!(matches!(
            cfg.breakage,
            Some(BreakageConfig::CombinedStress { .. })
        ));
    }

    #[test]
    fn bond_config_with_file_fields() {
        let toml_str = r#"
normal_stiffness = 1e7
file = "data.lammps"
format = "lammps_data"
"#;
        let cfg: BondConfig = toml::from_str(toml_str).unwrap();
        assert_eq!(cfg.file.as_deref(), Some("data.lammps"));
        assert_eq!(cfg.format.as_deref(), Some("lammps_data"));
    }

    #[test]
    fn extend_ghost_cutoff_respects_max_bond_r0() {
        // Registry with a BondStore carrying a known max r0; Domain starts with
        // a tiny ghost_cutoff. The system should bump it to r0 × multiplier.
        let mut app = App::new();

        let mut bond_store = BondStore::new();
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 2,
            bond_type: 0,
            r0: 0.002,
        }]);
        bond_store.bonds.push(vec![
            BondEntry {
                partner_tag: 1,
                bond_type: 0,
                r0: 0.002,
            },
            BondEntry {
                partner_tag: 3,
                bond_type: 0,
                r0: 0.005,
            }, // max
        ]);
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 2,
            bond_type: 0,
            r0: 0.005,
        }]);

        let mut registry = AtomDataRegistry::new();
        let atom = make_atoms(bond_store.len());
        registry.register_for_atoms(bond_store, &atom).unwrap();

        let mut domain = soil_core::Domain::new();
        domain.ghost_cutoff = 0.001; // deliberately too small

        app.add_resource(registry);
        app.add_resource(domain);
        app.add_resource(BondConfig {
            ghost_cutoff_multiplier: 2.5,
            ..BondConfig::default()
        });
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_update_system(extend_ghost_cutoff_for_bonds, ParticleSimScheduleSet::Force);
        app.organize_systems();
        app.run();

        let domain = app.get_resource_ref::<soil_core::Domain>().unwrap();
        // max r0 = 0.005, multiplier = 2.5 → required = 0.0125
        assert!(
            (domain.ghost_cutoff - 0.0125).abs() < 1e-12,
            "expected ghost_cutoff ≈ 0.0125, got {}",
            domain.ghost_cutoff
        );
    }

    #[test]
    fn extend_ghost_cutoff_disabled_when_multiplier_zero() {
        let mut app = App::new();

        let mut bond_store = BondStore::new();
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 2,
            bond_type: 0,
            r0: 0.005,
        }]);

        let mut registry = AtomDataRegistry::new();
        let atom = make_atoms(bond_store.len());
        registry.register_for_atoms(bond_store, &atom).unwrap();

        let mut domain = soil_core::Domain::new();
        domain.ghost_cutoff = 0.001;

        app.add_resource(registry);
        app.add_resource(domain);
        app.add_resource(BondConfig {
            ghost_cutoff_multiplier: 0.0,
            ..BondConfig::default()
        });
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_update_system(extend_ghost_cutoff_for_bonds, ParticleSimScheduleSet::Force);
        app.organize_systems();
        app.run();

        let domain = app.get_resource_ref::<soil_core::Domain>().unwrap();
        assert_eq!(domain.ghost_cutoff, 0.001);
    }

    #[test]
    fn extend_ghost_cutoff_never_shrinks() {
        let mut app = App::new();

        let mut bond_store = BondStore::new();
        bond_store.bonds.push(vec![BondEntry {
            partner_tag: 2,
            bond_type: 0,
            r0: 0.002,
        }]);

        let mut registry = AtomDataRegistry::new();
        let atom = make_atoms(bond_store.len());
        registry.register_for_atoms(bond_store, &atom).unwrap();

        let mut domain = soil_core::Domain::new();
        domain.ghost_cutoff = 0.05; // already larger than 0.002 × 2.5 = 0.005

        app.add_resource(registry);
        app.add_resource(domain);
        app.add_resource(BondConfig {
            ghost_cutoff_multiplier: 2.5,
            ..BondConfig::default()
        });
        app.add_resource(CommResource(Box::new(SingleProcessComm::new())));
        app.add_update_system(extend_ghost_cutoff_for_bonds, ParticleSimScheduleSet::Force);
        app.organize_systems();
        app.run();

        let domain = app.get_resource_ref::<soil_core::Domain>().unwrap();
        assert_eq!(
            domain.ghost_cutoff, 0.05,
            "must not shrink an already-larger cutoff"
        );
    }

    #[test]
    fn bond_config_without_file_fields() {
        let toml_str = r#"
auto_bond = true
normal_stiffness = 1e7
"#;
        let cfg: BondConfig = toml::from_str(toml_str).unwrap();
        assert!(cfg.file.is_none());
        assert!(cfg.auto_bond);
    }
}
