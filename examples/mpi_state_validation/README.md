# mpi_state_validation

Checks that per-particle state stays with its particle through sorting, migration
between ranks and a restart. It builds its own configurations and needs no input.

```bash
cargo build --release --example mpi_state_validation
for n in 1 2 4; do mpiexec -n $n target/release/examples/mpi_state_validation; done
```

Each run prints one `RESULT` line per check and exits non-zero if any fails. Two
ranks use the `2x1x1` and `1x2x1` grids, four ranks `2x2x1` and `1x4x1`. Every
grid runs without sorting (bincode checkpoint) and with a sort every 7 steps
(JSON checkpoint).

| Check | Requirement |
|---|---|
| Static group | At every step, exactly the atoms that started in the region are members and move with the group's `move_linear` velocity |
| Checkpoint | Every bond of the four moving chains is present after 2001 steps; on several ranks, bonded beads have changed rank and some bonds join beads of two ranks |
| History | Contact history, bonds, bond shear, rotation and axis equal the saved values after loading |
| Motion | Position, velocity and angular velocity equal the saved values, and still match an uninterrupted run 2000 steps later |
| Bond creation | A restart with `auto_bond` bonds the chains after a run without bonding, keeps exactly the bonds of a run that bonded one chain, and creates none after a run whose bonds all broke |

The tolerance is `1e-9`, relative to the largest value of each quantity. Positions
are compared by nearest periodic image. A restart must use the rank count that
wrote the checkpoint.
