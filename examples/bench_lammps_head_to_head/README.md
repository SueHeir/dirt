# `bench_lammps_head_to_head` — Live DIRT vs LAMMPS (`GRANULAR` / `RIGID` / `BPM`) Parity & MPI Strong Scaling

**Evidence tier:** Cross-code (live execution of DIRT against local LAMMPS **22 Jul 2025 - Update 4**, `/home/suehr/.local/bin/lmp`, compiled with `GRANULAR`, `RIGID`, and `BPM` packages, OpenMPI 5.0.10) + analytical stiffness anchor on Case 3.

Both solvers start from the **exact same generated initial state** (positions, velocities, radii, rigid-clump COMs/orientations, and bond topology), use identical contact/rigid/bond equations, identical timestep `dt`, identical neighbor rebuild cadence, and identical MPI processor grids `(px, py, pz)`.

## Canonical Cases

| Case | Packages | Parity setup (1 rank) | Scaling setup (1, 2, 4, 8 ranks) |
|---|---|---|---|
| **1. `granular_pour`** | `GRANULAR` (`hertz/material` + Tsuji + Mindlin) vs `GranularDefaultPlugins` + `WallPlugin` | 1,000 glass spheres (`R = 2 mm`, `E = 50 MPa`, `e = 0.5`, `μ = 0.3`) pouring under gravity onto a frictional floor (`15,000` steps, `dt = 1e-5 s`) | 16,000 spheres × 3,000 steps (`48.0M` atom-steps), `(px, py, 1)` periodic x/y |
| **2. `rotating_drum`** | `RIGID` + `GRANULAR` (`fix rigid/small molecule` + rotating `wall/gran/region`) vs `ClumpPlugin` + rotating cylinder wall | 300 touching 2-sphere rigid dimers (600 sub-spheres, `R = 2 mm`, `μ = 0.5`) in a drum (`R_drum = 50 mm`, `Ω = 3 rad/s`, `250,000` steps = `2.5 s`, `dt = 1e-5 s`; steady-state avalanching window `t ≥ 1.2 s`) | 4,000 rigid dimers (8,000 sub-spheres) × 3,000 steps (`24.0M` atom-steps), `(1, 1, pz)` along periodic drum axis |
| **3. `bpm_tension`** | `BPM` (`bond_style bpm/spring smooth no`) vs `DemBondPlugin` (`axial_strain` breakage) | 21×6×6 3D bonded bar (756 atoms, 1,980 bonds, `K_n = 1e6 N/m`, `γ_n = 2 N·s/m`, `ε_c = 0.01`, `v_pull = 0.25 m/s`, `12,000` steps, `dt = 2e-7 s`) | 80×12×12 bar (11,520 atoms, 32,496 bonds) × 4,000 steps (`46.1M` atom-steps), `(px, py, 1)` |

## Physics Parity Results (`elizabeth-hpc`)

All three canonical cases **PASS** every declared gate:

| Case | Observable | DIRT | LAMMPS | Error | Pass band | Verdict |
|---|---|---|---|---|---|---|
| **1. Granular pour** | Settled mean height `⟨z⟩_final` | `13.8707 mm` | `13.8529 mm` | `0.128%` | `≤ 2.0%` | **PASS** |
| | Settled gravitational PE | `1.1399e-2 J` | `1.1385e-2 J` | `0.128%` | `≤ 2.0%` | **PASS** |
| | Bulk packing fraction `φ` | `0.5709` | `0.5716` | `0.128%` | `≤ 2.0%` | **PASS** |
| | Full-trajectory `⟨z(t)⟩` RMSE | — | — | `0.045%` | `≤ 2.0%` | **PASS** |
| **2. Rotating drum** | Steady-state COM lift angle `θ̄` (`t ≥ 1.2 s`, avalanching plateau `~29°–46°`) | `37.599°` (`±5.18°`) | `37.983°` (`±5.73°`) | `0.385°` | `≤ 3.0°` | **PASS** |
| | Steady-window drift `|dθ/dt|` (`t ≥ 1.2 s`, vs `Ω = 171.9°/s`) | `+1.80°/s` | `+1.87°/s` | — | `≤ 5.0°/s` | **PASS** |
| | Steady-state COM radius `r̄_COM` | `39.388 mm` | `39.280 mm` | `0.216% R_drum` | `≤ 5.0%` | **PASS** |
| **3. BPM tension** | Elastic slope `dF_x/dε` (theory `72,000 N`) | `71868.986878 N` | `71868.986859 N` | `2.73e-10` | `≤ 0.5%` | **PASS** |
| | Peak tensile force `F_peak` | `720.556326 N` | `720.556326 N` | `0.000%` | `≤ 1.0%` | **PASS** |
| | Failure strain `ε_peak` | `0.0100` | `0.0100` | `0.000%` | `≤ 1.0%` | **PASS** |
| | Post-fracture broken bonds | `432` | `432` | `0` (exact) | exact match | **PASS** |

Before the December 2026 fixes the settled heights differed by `0.022%` and the lift angles
by `0.315°`. Case 3 is unchanged.

Case 2 now damps each contact with the mass of the whole dimer, as LAMMPS does. Over the first
`0.05 s` the RMS difference in translational kinetic energy fell from `0.73%` to `0.045%` of its
largest value. The difference in the steady lift angle was `0.213°` before and is now `0.385°`, but one
run cannot resolve that change: over eight starting states (seeds 42 to 49) the angle of a
single run varies by `0.17°`. The means are `37.83°` for DIRT and `37.86°` for LAMMPS, a
difference of `0.02° ± 0.08°`; with the old damping it was `0.12° ± 0.11°`.

![Case 1: Hertzian Granular Pour/Packing](plots/case1_granular_pour.png)
![Case 2: Rotating Drum Rigid Clumps](plots/case2_rotating_drum.png)
![Case 3: BPM Uniaxial Tension and Breakage](plots/case3_bpm_tension.png)

## Throughput & MPI Strong Scaling (`elizabeth-hpc`, AMD Ryzen 9 9955HX 16-core, median of 3 reps)

| Case | Ranks | DIRT (M atom-steps/s) | LAMMPS (M atom-steps/s) | DIRT / LAMMPS | DIRT Speedup | LAMMPS Speedup |
|---|---:|---:|---:|---:|---:|---:|
| **1. Granular pour** (16,000 atoms) | 1 | `16.99` | `25.00` | `0.68×` | `1.00×` | `1.00×` |
| | 2 | `29.68` | `46.41` | `0.64×` | `1.75×` | `1.86×` |
| | 4 | `51.76` | `88.32` | `0.59×` | `3.05×` | `3.53×` |
| | 8 | `91.49` | `152.97` | `0.60×` | `5.39×` | `6.12×` |
| **2. Rotating drum** (8,000 atoms / 4,000 clumps) | 1 | `9.26` | `9.43` | `0.98×` | `1.00×` | `1.00×` |
| | 2 | `16.52` | `17.17` | `0.96×` | `1.78×` | `1.82×` |
| | 4 | `30.27` | `34.06` | `0.89×` | `3.27×` | `3.61×` |
| | 8 | `51.49` | `58.28` | `0.88×` | `5.56×` | `6.18×` |
| **3. BPM tension** (11,520 atoms / 32,496 bonds) | 1 | `3.53` | `21.86` | `0.16×` | `1.00×` | `1.00×` |
| | 2 | `5.44` † | `39.75` | `0.14×` † | `1.54×` † | `1.82×` |
| | 4 | `8.45` † | `69.16` | `0.12×` † | `2.39×` † | `3.16×` |
| | 8 | `8.27` † | `110.69` | `0.07×` † | `2.34×` † | `5.06×` |

The drum was timed before contacts were damped with the mass of the whole dimer.

LAMMPS itself ran up to `2.2×` faster than in the previous table, so the changes reflect the
state of the machine as well as the code.

† **Withdrawn.** `auto_bond` did not bond particles on different ranks, so these runs pulled
bars that were cut at the rank boundaries. That bug is fixed:

| Ranks | Bonds before | Bonds now | Final kinetic energy before | Final kinetic energy now |
|---:|---:|---:|---:|---:|
| 1 | 32,496 | 32,496 | `2.8773e-3 J` | `2.8773e-3 J` |
| 2 | 32,352 | 32,496 | `3.5654e-3 J` | `2.8773e-3 J` |
| 4 | 32,064 | 32,496 | `7.4632e-4 J` | `2.8773e-3 J` |
| 8 | 31,104 | 32,496 | `7.4632e-4 J` | `2.8773e-3 J` |

The rates need a new measurement on an idle machine. On a shared one, the median of three runs
on 1, 2, 4 and 8 ranks was `1.24`, `2.08`, `4.47` and `4.34` M atom-steps/s before the fix and
`1.12`, `2.44`, `3.14` and `4.51` after it, with up to a factor of two between repeated runs.
The parity results use one rank and are byte-identical with the fix.

Case 3 parity is also independent of the rank count now: its trace is byte-identical on 1, 2, 4
and 8 ranks, with 432 broken bonds. Before the breakage fix, 4 and 8 ranks counted 414, because
bonds that broke across a rank boundary were removed by one rank only.

![MPI Strong Scaling](plots/mpi_strong_scaling.png)

*The case 3 panels show the withdrawn runs.*

## Honest Read & Known Limitations

1. **Cross-code agreement ≠ physical truth.** Passing these gates proves implementation parity between DIRT and LAMMPS under shared Hertz–Tsuji–Mindlin, rigid-multisphere, and linear-brittle BPM equations — not physical accuracy against experiment.
2. **Rotating cylinder wall lives in the example binary.** `dirt_wall::WallCylinder` is currently static (no `omega` parameter), so `bench_lammps_head_to_head/main.rs` implements `rotating_drum_wall_force` with an MPI-migrating `DrumSpring` `AtomData` column using `dirt_wall`'s exact Hertz–Tsuji–Mindlin equations. Promoting `omega` into `dirt_wall::WallCylinder` is tracked as a follow-up.
3. **Touching (non-overlapping) rigid dimers.** Using non-overlapping dimers avoids Monte Carlo overlap-volume inertia differences (LAMMPS `fix rigid/small` sums sphere inertias via parallel-axis theorem without subtracting overlap volume). Overlapping-clump inertia parity is not tested here.
4. **Dynamic grip groups.** In Case 3 both grip groups use `dynamic = true`, which is exact for stationary and monotonically pulling grips. Static groups used to hold the wrong atoms after the bin sort at step 0. That bug is fixed in SOIL and covered by [`mpi_state_validation`](../mpi_state_validation/README.md); the harness has not been switched to static groups.
5. **BPM throughput bottleneck.** DIRT's `DemBondPlugin` is `0.16×` of LAMMPS `bpm/spring` on one rank (the rates on more ranks are withdrawn, see above) primarily because `dirt_bond::bond_force` allocates and rebuilds a `HashMap<u32, usize>` (`tag_to_index`) of all atoms every timestep, runs the full 4-channel beam kernel + granular pair loop even when rotational channels are zero, and uses a `2.5 × r_0` ghost cutoff that bloats halos on thin subdomains.

## Reproduce

```bash
source ~/projects/.build-env
cargo build --release --example bench_lammps_head_to_head
H2H_REPS=3 $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py all
```
