//! Keeps the progress of rate insertion in checkpoints.

use soil_core::{ParticlesWith, Write};
use soil_print::RestartConfig;

use super::*;

/// Identifies a rate block between runs. Its rate, interval, end and limit may change.
fn block_key(config: &InsertConfig) -> f64 {
    let identity = format!(
        "{:?} {:?} {:?} {:?} {:?} {:?} {:?}",
        config.material,
        config.radius,
        config.density,
        config.region,
        config.seed.unwrap_or(0),
        config.rate_start.unwrap_or(0),
        [
            config.velocity,
            config.velocity_x,
            config.velocity_y,
            config.velocity_z,
        ],
    );
    let hash = identity.bytes().fold(0x811c_9dc5_u32, |hash, byte| {
        (hash ^ u32::from(byte)).wrapping_mul(0x0100_0193)
    });
    f64::from(hash)
}

/// Gives the next checkpoint the number of steps done and the count of each rate block.
pub(super) fn attach_rate_record(
    particles: ParticlesWith<'_, Write<DemAtom>>,
    rate_state: Res<RateInsertState>,
    run_state: Res<RunState>,
) {
    let steps_done = run_state.total_cycle + rate_state.step_offset + 1;
    let blocks = rate_state.entries.iter();
    let counts = blocks.flat_map(|e| [block_key(&e.config), f64::from(e.total_inserted)]);
    let record = std::iter::once(steps_done as f64).chain(counts).collect();
    particles.with(|mut dem| dem.attach_record(record));
}

/// Removes the record from the particles after the checkpoint.
pub(super) fn detach_rate_record(particles: ParticlesWith<'_, Write<DemAtom>>) {
    particles.with(|mut dem| dem.detach_record());
}

/// Returns the first record that is not empty on any rank, on every rank.
fn share_record(comm: &CommResource, record: Vec<f64>) -> Vec<f64> {
    if comm.rank() != 0 {
        comm.send_f64(0, &record);
        return comm.recv_f64(0);
    }
    let others = (1..comm.size()).map(|rank| comm.recv_f64(rank));
    let records: Vec<_> = std::iter::once(record).chain(others).collect();
    let record = records.into_iter().find(|record| !record.is_empty());
    let record = record.unwrap_or_default();
    for rank in 1..comm.size() {
        comm.send_f64(rank, &record);
    }
    record
}

/// Largest number of particles a block can have added in the first `steps` steps.
fn count_by_schedule(config: &InsertConfig, steps: usize) -> u32 {
    let start = config.rate_start.unwrap_or(0);
    let end = config.rate_end.map_or(steps, |end| steps.min(end + 1));
    let interval = config.rate_interval.unwrap_or(1).max(1);
    let events = end.saturating_sub(start).div_ceil(interval) as u64;
    let count = events * u64::from(config.rate.unwrap_or(0));
    count.min(u64::from(config.rate_limit.unwrap_or(u32::MAX))) as u32
}

/// Warns about rate blocks that a restart can tell apart only by their order.
fn warn_about_twins(entries: &[RateInsertEntry]) {
    for (n, entry) in entries.iter().enumerate() {
        let key = block_key(&entry.config);
        if let Some(twin) = entries[..n]
            .iter()
            .position(|e| block_key(&e.config) == key)
        {
            eprintln!(
                "WARNING: rate blocks {} and {} have the same material, radius, density, region, \
                 velocity, seed and rate_start. A restart tells them apart by their order, so keep \
                 it, or give them different seeds.",
                twin + 1,
                n + 1,
            );
        }
    }
}

/// Continues rate insertion where a loaded checkpoint stopped.
pub(super) fn resume_rate_insertion(
    particles: ParticlesWith<'_, Write<DemAtom>>,
    restart: Option<Res<RestartConfig>>,
    comm: Res<CommResource>,
    run_state: Res<RunState>,
    mut rate_state: ResMut<RateInsertState>,
) {
    if comm.rank() == 0 {
        warn_about_twins(&rate_state.entries);
    }
    if rate_state.entries.is_empty() || !restart.is_some_and(|config| config.read) {
        return;
    }
    let loaded = particles.with(|mut dem| dem.take_loaded_record());
    let rows = comm.all_reduce_sum_f64(f64::from(u8::from(loaded.is_some())));
    if rows == 0.0 && run_state.total_cycle == 0 {
        return; // no checkpoint was found
    }
    let record = share_record(&comm, loaded.unwrap_or_default());
    let Some((&steps_done, counts)) = record.split_first() else {
        let steps_done = run_state.total_cycle;
        for (n, entry) in rate_state.entries.iter_mut().enumerate() {
            entry.total_inserted = count_by_schedule(&entry.config, steps_done);
            if entry.total_inserted == 0 {
                continue; // the block had not started
            }
            if let (Some(limit), 0) = (entry.config.rate_limit, comm.rank()) {
                // In one write, so that the output of another rank cannot split it.
                let text = format!(
                    "WARNING: the checkpoint does not record how many particles rate insertion \
                     has added. Rate block {} continues with {} of at most {limit}, the number \
                     its rate and interval give for the {steps_done} steps done.\n",
                    n + 1,
                    entry.total_inserted,
                );
                eprint!("{text}");
            }
        }
        return;
    };
    rate_state.step_offset = (steps_done as usize).saturating_sub(run_state.total_cycle);
    let mut counts: Vec<_> = counts
        .chunks_exact(2)
        .map(|c| (c[0], c[1] as u32))
        .collect();
    for (n, entry) in rate_state.entries.iter_mut().enumerate() {
        let key = block_key(&entry.config);
        match counts.iter().position(|&(saved, _)| saved == key) {
            Some(at) => entry.total_inserted = counts.remove(at).1,
            None if comm.rank() == 0 => println!(
                "DemAtomInsert: rate block {} is not in the checkpoint and starts with 0 particles",
                n + 1
            ),
            None => {}
        }
    }
}
