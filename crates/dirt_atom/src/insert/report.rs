//! Warnings about the start of a run, printed when it is complete.

use soil_core::{ParticlesWith, Read};

use super::*;

/// Collects warnings of the blocks at the start until the first step.
///
/// Every rank adds the same warnings; rank 0 prints them. A loaded checkpoint discards those of
/// the first stage, because it replaces the particles.
#[derive(Default)]
pub struct StartReport {
    warnings: Vec<String>,
    /// Why a block is incomplete because of an earlier one.
    pub(super) blocked: Option<String>,
}

impl StartReport {
    /// Adds a warning, without the leading `WARNING:`.
    pub fn warn(&mut self, warning: String) {
        self.warnings.push(warning);
    }

    /// Warns if only `placed` of the `requested` particles or clumps fit into the region of a block.
    pub fn warn_if_full(&mut self, block: &str, placed: u32, requested: u32, kind: &str) {
        if placed < requested {
            self.warn(format!(
                "{block}: only {placed} of {requested} {kind} fit into its region. Enlarge the \
                 region or reduce the count."
            ));
        }
    }

    /// Warns if `dropped` of `total` particles or clumps lie outside the box.
    pub fn warn_if_outside(&mut self, block: &str, dropped: u32, total: u32, kind: &str) {
        if dropped > 0 {
            self.warn(outside_warning(block, dropped, total, kind));
        }
    }

    /// Prints the warnings once, on rank 0.
    pub fn print(&mut self, comm: &CommResource) {
        for warning in std::mem::take(&mut self.warnings) {
            if comm.rank() == 0 {
                // In one piece, because `mpirun` can mix the output of ranks between two writes.
                let line = format!("WARNING: {warning}\n");
                eprint!("{line}");
            }
        }
    }
}

/// Attempts after which [`is_long_placement`] is true: some tenths of a second.
const LONG_PLACEMENT: u64 = 100_000;

/// Whether a block should now say, once, that it is still placing particles.
pub fn is_long_placement(attempts: u64) -> bool {
    attempts == LONG_PLACEMENT
}

pub(super) fn outside_warning(block: &str, dropped: u32, total: u32, kind: &str) -> String {
    format!("{block}: {dropped} of {total} {kind} lie outside the box and were dropped.")
}

/// `kept` alone, or `kept of requested` if they differ.
pub fn kept_of(kept: u32, requested: u32) -> String {
    if kept == requested {
        kept.to_string()
    } else {
        format!("{kept} of {requested}")
    }
}

/// Discards the report if a checkpoint has replaced the particles of the start, and otherwise
/// stops every rank if an earlier block left no room for a later one.
pub(super) fn check_start(
    comm: Res<CommResource>,
    particles: ParticlesWith<'_, Read<DemAtom>>,
    mut report: ResMut<StartReport>,
) {
    if report.warnings.is_empty() && report.blocked.is_none() {
        return;
    }
    let loaded = particles.with(|dem| f64::from(u8::from(dem.was_loaded())));
    if comm.all_reduce_sum_f64(loaded) > 0.0 {
        *report = StartReport::default();
    } else if let Some(message) = report.blocked.take() {
        panic!("{message}");
    }
}

/// Prints the warnings at the first step of a stage, after the output of all setup systems.
pub(super) fn print_start_report(comm: Res<CommResource>, mut report: ResMut<StartReport>) {
    report.print(&comm);
}
