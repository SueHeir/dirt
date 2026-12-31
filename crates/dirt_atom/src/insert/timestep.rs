//! Automatic timestep for runs without `dt`.

use super::*;

/// Fraction of the Rayleigh time that one step may take.
const RAYLEIGH_FRACTION: f64 = 0.15;

/// Timestep of a run in which no particle is known (s).
const UNKNOWN_TIMESTEP: f64 = 0.15e-3;

/// Contacts that one particle can press against at the same time in a dense packing.
const HOOKE_CONTACTS: f64 = 6.0;

/// Lets plugins limit the automatic timestep of a stage, before or after it is set.
#[derive(Default)]
pub struct TimestepLimits {
    /// The last stage whose timestep is set, and whether it is automatic.
    set: Option<(usize, bool)>,
    /// Limits for a stage whose timestep is not set yet.
    early: Vec<(usize, &'static str, f64)>,
}

impl TimestepLimits {
    /// Limits an automatic timestep to the smallest `timestep` of any rank, and names the `cause`.
    ///
    /// Every rank must call this in the same setup systems of `stage`.
    pub fn limit(
        &mut self,
        comm: &CommResource,
        atoms: &mut Atom,
        stage: usize,
        cause: &'static str,
        timestep: f64,
    ) {
        let timestep = comm.all_reduce_min_f64(timestep);
        match self.set {
            Some((set, automatic)) if set == stage => {
                if automatic && timestep < atoms.dt {
                    atoms.dt = timestep;
                    if comm.rank() == 0 {
                        println!("Timestep limited by {cause}");
                        println!("Using {timestep} for delta time");
                    }
                }
            }
            _ => self.early.push((stage, cause, timestep)),
        }
    }

    /// Marks the timestep of `stage` as set and returns the limits that came before.
    fn set(&mut self, stage: usize, automatic: bool) -> Vec<(&'static str, f64)> {
        self.set = Some((stage, automatic));
        let early = std::mem::take(&mut self.early).into_iter();
        let current = early.filter(|&(limited, ..)| limited == stage);
        current
            .map(|(_, cause, timestep)| (cause, timestep))
            .collect()
    }
}

/// Timestep for springs whose fastest vibration has the squared angular frequency
/// `stiffness_over_mass`: a fifth of the stability limit `2 / ω` of the integrator.
pub fn spring_timestep(stiffness_over_mass: f64) -> f64 {
    0.4 / stiffness_over_mass.sqrt()
}

/// Rayleigh wave transit time `π r / α · √(ρ/G)`, with `α ≈ 0.1631 ν + 0.8766` and
/// `G = E / (2 (1 + ν))`.
fn rayleigh_time(materials: &MaterialTable, material: usize, radius: f64, density: f64) -> f64 {
    let youngs_mod = materials.youngs_mod[material];
    let poisson_ratio = materials.poisson_ratio[material];
    let g = youngs_mod / (2.0 * (1.0 + poisson_ratio));
    let alpha = 0.1631 * poisson_ratio + 0.876605;
    PI * radius / alpha * (density / g).sqrt()
}

/// Largest timesteps for the Hooke contacts, and for the rolling and twisting resistance, of a
/// sphere with any registered material, which includes those of the walls.
///
/// A sphere in a clump resists its contacts at least as much as it would alone, because the rest
/// of the body only adds mass. So the limits of the single sphere also hold for clumps.
fn contact_timesteps(
    materials: &MaterialTable,
    material: usize,
    radius: f64,
    density: f64,
) -> [f64; 2] {
    let largest = |pairs: &[Vec<f64>]| pairs[material].iter().copied().fold(0.0, f64::max);
    let mass = density * 4.0 / 3.0 * PI * radius.powi(3);
    let inertia = 0.4 * mass * radius * radius;
    let hooke = if materials.contact_model == "hooke" {
        // A tangential spring also turns the sphere: 1/m + r²/I = 3.5/m.
        let stiffness = largest(&materials.kn_ij).max(3.5 * largest(&materials.kt_ij));
        spring_timestep(HOOKE_CONTACTS * 2.0 * stiffness / mass)
    } else {
        f64::INFINITY
    };
    let mut rotation = f64::INFINITY;
    let mut limit = |stiffness: f64, damping: f64| {
        rotation = rotation
            .min(spring_timestep(2.0 * stiffness / inertia))
            .min(0.4 / (2.0 * damping / inertia));
    };
    match materials.rolling_model.as_str() {
        "sds" => limit(
            largest(&materials.rolling_stiffness_ij),
            largest(&materials.rolling_damping_ij),
        ),
        "type_c" => limit(largest(&materials.rolling_stiffness_ij), 0.0),
        _ => {}
    }
    if materials.twisting_model == "sds" {
        limit(
            largest(&materials.twisting_stiffness_ij),
            largest(&materials.twisting_damping_ij),
        );
    }
    [hooke, rotation]
}

/// Sets the timestep of the stage: its `dt`, or else a step that every known stiffness allows.
///
/// The automatic step is the smallest of
/// - 15% of the Rayleigh time of the smallest particle, present or in a `rate` block,
/// - a fifth of the stability limit of Hooke contacts, and of rolling and twisting springs,
/// - the step of the checkpoint, in the first stage of a resumed run.
///
/// Plugins with other springs or dampers, such as bonds, limit it through [`TimestepLimits`].
/// It does not know the speed of impacts, or forces from outside DIRT.
#[allow(clippy::too_many_arguments)]
pub(super) fn calculate_delta_time(
    comm: Res<CommResource>,
    mut atoms: ResMut<Atom>,
    registry: Res<AtomDataRegistry>,
    materials: Res<MaterialTable>,
    run_config: Res<RunConfig>,
    scheduler_manager: Res<SchedulerManager>,
    rate_state: Option<Res<RateInsertState>>,
    mut plugin_limits: ResMut<TimestepLimits>,
) {
    // If the current stage specifies an explicit dt, use it directly.
    let index = scheduler_manager.index;
    let config_dt = run_config.current_stage(index).dt;
    let early = plugin_limits.set(index, config_dt <= 0.0);
    if config_dt > 0.0 {
        atoms.dt = config_dt;
        if comm.rank() == 0 {
            println!("Using {} for delta time (from config)", config_dt);
        }
        return;
    }

    let dem = registry.expect::<DemAtom>("calculate_delta_time");
    let mut rayleigh = f64::INFINITY;
    let mut contacts = [f64::INFINITY; 2];
    let mut add = |rayleigh: &mut f64, material: usize, radius: f64, density: f64| {
        *rayleigh = rayleigh_time(&materials, material, radius, density).min(*rayleigh);
        for (limit, timestep) in contacts
            .iter_mut()
            .zip(contact_timesteps(&materials, material, radius, density))
        {
            *limit = limit.min(timestep);
        }
    };
    for i in 0..dem.radius.len() {
        let material = atoms.atom_type[i] as usize;
        add(&mut rayleigh, material, dem.radius[i], dem.density[i]);
    }
    let mut later = f64::INFINITY;
    for entry in rate_state.iter().flat_map(|state| &state.entries) {
        let prepared = &entry.prepared;
        let radius = prepared.radius.smallest().unwrap_or_else(|mean| {
            if comm.rank() == 0 {
                eprintln!(
                    "WARNING: a rate block draws radii from a Gaussian distribution that reaches \
                     zero. The automatic timestep cannot cover its smallest particles; it uses \
                     the mean radius. Set `dt` in [[run]]."
                );
            }
            mean
        });
        let material = prepared.mat_idx as usize;
        add(&mut later, material, radius, prepared.density);
    }

    let saved = if index == 0 && dem.was_loaded() {
        atoms.dt
    } else {
        f64::INFINITY
    };
    let mut limits = vec![
        ("the Rayleigh time", rayleigh * RAYLEIGH_FRACTION),
        ("particles of a rate block", later * RAYLEIGH_FRACTION),
        ("Hooke contact stiffness", contacts[0]),
        ("rolling or twisting resistance", contacts[1]),
        ("the step of the checkpoint", saved),
    ];
    limits.extend(early);
    for (_, timestep) in &mut limits {
        *timestep = comm.all_reduce_min_f64(*timestep);
    }

    let (cause, mut dt) =
        limits[1..]
            .iter()
            .copied()
            .fold(limits[0], |a, b| if b.1 < a.1 { b } else { a });
    if dt == f64::INFINITY {
        dt = UNKNOWN_TIMESTEP;
        if comm.rank() == 0 {
            eprintln!(
                "WARNING: no particle is known at the start of this stage, so the automatic \
                 timestep is a guess. Set `dt` in [[run]]."
            );
        }
    } else if cause != limits[0].0 && comm.rank() == 0 {
        println!("Timestep limited by {cause}");
    }
    if comm.rank() == 0 {
        println!("Using {} for delta time", dt);
    }
    atoms.dt = dt;
}
