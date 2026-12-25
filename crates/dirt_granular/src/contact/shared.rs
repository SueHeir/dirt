use super::*;
pub(super) fn is_mindlin_rescale(model: &str) -> bool {
    matches!(
        model,
        "mindlin_rescale" | "mindlin_rescale_force" | "mindlin_rescale/force"
    )
}

pub(super) fn is_mindlin_force_history(model: &str) -> bool {
    matches!(model, "mindlin_rescale_force" | "mindlin_rescale/force")
}

pub(super) fn zero_contact_history() -> ContactHistory {
    [0.0; CONTACT_HISTORY_LEN]
}

/// Inverse rolling inertia `1 / (7/5 m r²)` of atom `i` about a contact; 0 if its spin is held.
///
/// A clump sphere counts with the mass of its whole body.
#[inline]
pub(super) fn inverse_rolling_inertia(
    atoms: &Atom,
    dem: &DemAtom,
    bodies: Option<&BodyMass>,
    i: usize,
) -> f64 {
    let mass = match bodies.and_then(|bodies| bodies.get(i)) {
        Some(mass) => mass,
        None if dem.inv_inertia[i] > 0.0 => atoms.mass[i] as f64,
        None => return 0.0,
    };
    1.0 / (1.4 * mass * dem.radius[i] * dem.radius[i])
}

/// Which pairs to process during an overlapped force calculation.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ForcePass {
    /// Process every pair in one pass.
    All,
    /// Process local-local pairs while communication is in flight.
    Interior,
    /// Process ghost-boundary pairs after communication completes.
    Boundary,
}
