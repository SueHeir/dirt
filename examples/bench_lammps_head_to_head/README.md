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
| **1. Granular pour** | Settled mean height `⟨z⟩_final` | `13.8560 mm` | `13.8529 mm` | `0.022%` | `≤ 2.0%` | **PASS** |
| | Settled gravitational PE | `6.8323e-3 J` | `6.8308e-3 J` | `0.022%` | `≤ 2.0%` | **PASS** |
| | Bulk packing fraction `φ` | `0.5715` | `0.5716` | `0.022%` | `≤ 2.0%` | **PASS** |
| | Full-trajectory `⟨z(t)⟩` RMSE | — | — | `0.040%` | `≤ 2.0%` | **PASS** |
| **2. Rotating drum** | Steady-state COM lift angle `θ̄` (`t ≥ 1.2 s`, avalanching plateau `~29°–46°`) | `37.669°` (`±6.23°`) | `37.983°` (`±5.73°`) | `0.315°` | `≤ 3.0°` | **PASS** |
| | Steady-window drift `|dθ/dt|` (`t ≥ 1.2 s`, vs `Ω = 171.9°/s`) | `+2.31°/s` | `+1.87°/s` | — | `≤ 5.0°/s` | **PASS** |
| | Steady-state COM radius `r̄_COM` | `39.340 mm` | `39.280 mm` | `0.120% R_drum` | `≤ 5.0%` | **PASS** |
| **3. BPM tension** | Elastic slope `dF_x/dε` (theory `72,000 N`) | `71868.986878 N` | `71868.986859 N` | `2.73e-10` | `≤ 0.5%` | **PASS** |
| | Peak tensile force `F_peak` | `720.556326 N` | `720.556326 N` | `0.000%` | `≤ 1.0%` | **PASS** |
| | Failure strain `ε_peak` | `0.0100` | `0.0100` | `0.000%` | `≤ 1.0%` | **PASS** |
| | Post-fracture broken bonds | `432` | `432` | `0` (exact) | exact match | **PASS** |

![Case 1: Hertzian Granular Pour/Packing](plots/case1_granular_pour.png)
![Case 2: Rotating Drum Rigid Clumps](plots/case2_rotating_drum.png)
![Case 3: BPM Uniaxial Tension and Breakage](plots/case3_bpm_tension.png)

## Throughput & MPI Strong Scaling (`elizabeth-hpc`, AMD Ryzen 9 9955HX 16-core, median of 3 reps)

| Case | Ranks | DIRT (M atom-steps/s) | LAMMPS (M atom-steps/s) | DIRT / LAMMPS | DIRT Speedup | LAMMPS Speedup |
|---|---:|---:|---:|---:|---:|---:|
| **1. Granular pour** (16,000 atoms) | 1 | `15.55` | `22.89` | `0.68×` | `1.00×` | `1.00×` |
| | 2 | `26.97` | `42.84` | `0.63×` | `1.73×` | `1.87×` |
| | 4 | `40.42` | `61.13` | `0.66×` | `2.60×` | `2.67×` |
| | 8 | `58.31` | `86.74` | `0.67×` | `3.75×` | `3.79×` |
| **2. Rotating drum** (8,000 atoms / 4,000 clumps) | 1 | `8.61` | `7.75` | **`1.11×`** | `1.00×` | `1.00×` |
| | 2 | `12.64` | `14.14` | `0.89×` | `1.47×` | `1.82×` |
| | 4 | `22.28` | `24.77` | `0.90×` | `2.59×` | `3.20×` |
| | 8 | `32.12` | `44.24` | `0.73×` | `3.73×` | `5.71×` |
| **3. BPM tension** (11,520 atoms / 32,496 bonds) | 1 | `2.79` | `18.53` | `0.15×` | `1.00×` | `1.00×` |
| | 2 | `4.88` | `32.25` | `0.15×` | `1.75×` | `1.74×` |
| | 4 | `7.15` | `54.60` | `0.13×` | `2.56×` | `2.95×` |
| | 8 | `4.22` | `51.48` | `0.08×` | `1.51×` | `2.78×` |

![MPI Strong Scaling](plots/mpi_strong_scaling.png)

## Honest Read & Known Limitations

1. **Cross-code agreement ≠ physical truth.** Passing these gates proves implementation parity between DIRT and LAMMPS under shared Hertz–Tsuji–Mindlin, rigid-multisphere, and linear-brittle BPM equations — not physical accuracy against experiment.
2. **Rotating cylinder wall lives in the example binary.** `dirt_wall::WallCylinder` is currently static (no `omega` parameter), so `bench_lammps_head_to_head/main.rs` implements `rotating_drum_wall_force` with an MPI-migrating `DrumSpring` `AtomData` column using `dirt_wall`'s exact Hertz–Tsuji–Mindlin equations. Promoting `omega` into `dirt_wall::WallCylinder` is tracked as a follow-up.
3. **Touching (non-overlapping) rigid dimers.** Using non-overlapping dimers avoids Monte Carlo overlap-volume inertia differences (LAMMPS `fix rigid/small` sums sphere inertias via parallel-axis theorem without subtracting overlap volume). Overlapping-clump inertia parity is not tested here.
4. **Static group + step-0 bin sort interaction.** In Case 3, DIRT's `sort_atoms_by_bin` runs at step 0 even when `sort_every = 0`, which permutes atom indices after static (`dynamic = false`) group masks are built; this harness uses `dynamic = true` for both grip groups (exact for stationary/monotonically-pulling grips) and reports the static-group remapping bug as a substrate follow-up.
5. **BPM throughput bottleneck.** DIRT's `DemBondPlugin` is `0.15×` of LAMMPS `bpm/spring` on 1–4 ranks and degrades at 8 ranks (`4×2×1` grid) primarily because `dirt_bond::bond_force` allocates and rebuilds a `HashMap<u32, usize>` (`tag_to_index`) of all atoms every timestep, runs the full 4-channel beam kernel + granular pair loop even when rotational channels are zero, and uses a `2.5 × r_0` ghost cutoff that bloats halos on thin subdomains.

## Reproduce

```bash
source ~/projects/.build-env
cargo build --release --example bench_lammps_head_to_head
H2H_REPS=3 $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py all
```
