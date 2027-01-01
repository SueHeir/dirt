//! bench_column_collapse — validates granular column-collapse runout scaling
//! against the experimental aspect-ratio laws of Lube et al. (2004) and
//! Lajeunesse et al. (2004).
//!
//! A quasi-2D rectangular column of grains (initial width L0, height H) is held
//! against a vertical gate wall on a flat floor. Stage 1 ("settle") lets the
//! loosely-inserted column pack down under gravity into a static column. Stage 2
//! ("collapse") removes the gate on its first step; the column collapses and
//! spreads along +x until it comes to rest. The dimensionless runout
//! (L_f - L0)/L0 is expected to follow:
//!   (L_f - L0)/L0 ~ 1.2 a        (a <~ 2-3, linear regime)
//!   (L_f - L0)/L0 ~ 1.6 a^(2/3)  (a >~ 3,   power-law regime)
//! with a = H/L0.
//!
//! This recorder is analysis-free: it dumps the final (x, y, z, radius) of every
//! particle to `<output_dir>/data/column_collapse_results.csv`. All runout
//! extraction, regime fitting and PASS/FAIL live in `sweep.py`.
//!
//! ```bash
//! cargo run --release --example bench_column_collapse --no-default-features -- examples/bench_column_collapse/config.toml
//! ```

use dirt_core::dirt_atom::DemAtom;
use dirt_core::prelude::*;
use std::fmt::Write;
use std::fs;

#[cfg(test)]
mod ranks;

/// Name of the removable vertical gate wall (matches `name = "gate"` in config).
const GATE_NAME: &str = "gate";

/// Tracks gate release so it happens exactly once.
struct CollapseTracker {
    gate_opened: bool,
}

fn main() {
    run(App::new());
}

fn run(mut app: App) {
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(GravityPlugin)
        .add_plugins(WallPlugin);

    app.add_resource(CollapseTracker { gate_opened: false });

    // Remove the gate on the first step of the "collapse" stage.
    app.add_update_system(
        open_gate.run_if(in_stage("collapse")),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.add_update_system(
        dump_deposit.before(soil_core::UPDATE_CYCLE),
        ParticleSimScheduleSet::PostFinalIntegration,
    );

    app.start();
}

/// Deactivate the vertical gate wall on the first "collapse" step, releasing the
/// column. Static support removal — no per-particle contact state to reset.
fn open_gate(
    mut tracker: ResMut<CollapseTracker>,
    mut walls: ResMut<Walls>,
    run_state: Res<RunState>,
    comm: Res<CommResource>,
) {
    if tracker.gate_opened {
        return;
    }
    walls.deactivate_by_name(GATE_NAME);
    tracker.gate_opened = true;
    if comm.rank() == 0 {
        println!(
            "Step {}: gate removed — column released.",
            run_state.total_cycle
        );
    }
}

/// Write the deposit profile (x, y, z, radius of each particle, by tag) in the last step, so
/// `sweep.py` can extract the final runout L_f. Rank 0 writes the particles of all ranks.
fn dump_deposit(
    atoms: Res<Atom>,
    registry: Res<AtomDataRegistry>,
    run_config: Res<RunConfig>,
    run_state: Res<RunState>,
    manager: Res<SchedulerManager>,
    comm: Res<CommResource>,
    input: Res<Input>,
) {
    let stage = manager.index;
    if stage + 1 != run_config.num_stages()
        || run_state.cycle_count[stage] + 1 != run_state.cycle_remaining[stage]
    {
        return;
    }
    let dem = registry.expect::<DemAtom>("dump_deposit");
    let mut values = Vec::new();
    for i in 0..atoms.nlocal() as usize {
        let [x, y, z] = atoms.pos[i];
        let speed = atoms.vel[i]
            .iter()
            .map(|&v| (v as f64) * (v as f64))
            .sum::<f64>()
            .sqrt();
        values.extend([
            atoms.tag[i] as f64,
            x as f64,
            y as f64,
            z as f64,
            dem.radius[i],
            speed,
        ]);
    }
    if comm.rank() != 0 {
        comm.send_f64(0, &values);
        return;
    }
    for rank in 1..comm.size() {
        values.extend(comm.recv_f64(rank));
    }
    let mut grains: Vec<&[f64]> = values.chunks_exact(6).collect();
    grains.sort_by(|a, b| a[0].total_cmp(&b[0]));

    let out_dir = input
        .output_dir
        .clone()
        .unwrap_or_else(|| "examples/bench_column_collapse".to_string());
    let data_dir = format!("{}/data", out_dir);
    fs::create_dir_all(&data_dir).ok();
    let results_file = format!("{}/column_collapse_results.csv", data_dir);

    let mut rows = "x,y,z,radius\n".to_string();
    for grain in &grains {
        let [x, y, z, radius] = [grain[1], grain[2], grain[3], grain[4]];
        writeln!(rows, "{x:.10e},{y:.10e},{z:.10e},{radius:.10e}").unwrap();
    }
    fs::write(&results_file, rows).unwrap_or_else(|e| panic!("Cannot write {results_file}: {e}"));

    let vmax = grains.iter().fold(0.0, |max: f64, grain| max.max(grain[5]));
    println!(
        "FINAL: {} particles dumped -> {} (max |v| = {:.3e} m/s)",
        grains.len(),
        results_file,
        vmax
    );
}
