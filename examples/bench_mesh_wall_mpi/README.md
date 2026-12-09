# `bench_mesh_wall_mpi` — Rotating Flighted-Drum STL Mesh Wall MPI Invariance

Verifies that `dirt_wall`'s STL/BVH triangle-mesh wall contact (`WallMesh`),
rigid-body rotation (`MeshMotion::Rotate`), per-atom migrating wall friction
springs (`WallSpringStore`, `kind = 4`), and MPI-reduced per-mesh reaction
force/torque telemetry (`wall_reduce_mesh_telemetry`) are invariant under MPI
domain decomposition (`1×1×1` vs `2×1×1`).

## Geometry & Physics

- **Outer drum (`drum.stl`)**: Watertight 64-segment cylinder (`R = 0.045 m`,
  `half_height = 0.030 m`, `inside = true`), rotating at `ω = 14.0 rad/s` about
  the Z axis.
- **Diametral lifter flight (`flight.stl`)**: Watertight blade spanning
  `x ∈ [-0.043, 0.043] m`, `y ∈ [-0.0025, 0.0025] m`, `z ∈ [-0.028, 0.028] m`
  (`inside = false`), co-rotating with the drum at `ω = 14.0 rad/s`.
- **Particles**: 20 frictional glass spheres (`R = 0.003 m`, Hertz–Mindlin
  sliding/rolling/twisting friction, `newton = false`) under gravity
  (`g_y = -9.81 m/s²`), settling onto the rotating drum and lifter flight across
  the `x = 0` MPI rank boundary over 4000 steps (`dt = 2e-5 s`).

## Pass Band

- `1×1×1` vs `2×1×1` final particle position difference: `< 1e-10 m`
- `1×1×1` vs `2×1×1` final particle velocity difference: `< 1e-8 m/s`
- `1×1×1` vs `2×1×1` global reaction force difference on both meshes: `< 1e-9 N`
- `1×1×1` vs `2×1×1` global reaction torque difference on both meshes: `< 1e-10 N·m`
- Zero contact-count mismatches across all sampled steps, with active contacts
  on both `drum` and `flight` and particles on both sides of `x = 0`.

## Running

```bash
cargo build --release --example bench_mesh_wall_mpi
python3 examples/bench_mesh_wall_mpi/verify_mpi.py target/release/examples/bench_mesh_wall_mpi
```
