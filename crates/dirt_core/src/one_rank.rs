//! Keeps programs that write their results from one rank off several ranks.

use grass_app::prelude::*;
use soil_core::CommResource;

/// Ends the program on all ranks, with one message, if it was started on more than one.
///
/// For programs whose ranks would all write the same results file, or look only at their own
/// particles. Add it directly after [`CorePlugins`](crate::CorePlugins), before the program creates
/// any file. A build without MPI stops too when Open MPI starts several copies of it.
pub struct OneRankPlugin;

/// Rank and number of processes that `mpirun` of Open MPI gives to a program.
fn launched() -> (i32, i32) {
    let read = |name| {
        std::env::var(name)
            .ok()
            .and_then(|value| value.parse().ok())
    };
    let size = read("OMPI_COMM_WORLD_SIZE").unwrap_or(1);
    (read("OMPI_COMM_WORLD_RANK").unwrap_or(0), size)
}

impl Plugin for OneRankPlugin {
    fn build(&self, app: &mut App) {
        let comm = app
            .get_resource_ref::<CommResource>()
            .expect("OneRankPlugin must be added after CorePlugins");
        let (rank, size) = if comm.size() > 1 {
            (comm.rank(), comm.size())
        } else {
            launched()
        };
        if size == 1 {
            return;
        }
        if rank == 0 {
            eprintln!(
                "ERROR: this program runs on one rank only, not on {size}: each rank would write \
                 the same results file. Start it without mpirun."
            );
        }
        // An error makes mpirun end the other ranks, so the message must come first. Without MPI
        // the processes cannot wait for each other, and only the one with the message fails.
        comm.barrier();
        std::process::exit(i32::from(comm.size() > 1 || rank == 0));
    }
}
