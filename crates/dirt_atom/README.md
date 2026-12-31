# dirt_atom

Per-atom DEM data and material property tables for DIRT.

## What it does

`dirt_atom` provides the core per-atom data structures, material property system, and
particle insertion for Discrete Element Method (DEM) simulations on the SOIL substrate:

- **`DemAtom`** — Per-atom extension data (radius, density, inverse inertia, orientation,
  angular velocity/momentum, torque, rigid-body id), which moves with its particle between
  ranks and through checkpoints.
- **`MaterialTable`** — Named materials with mechanical properties (Young's modulus,
  Poisson's ratio, restitution, friction, cohesion/surface energy, rolling/twisting) plus
  precomputed per-pair mixing tables for contact-force evaluation.
- **`DemAtomPlugin`** — Registers `DemAtom` and builds the `MaterialTable` from
  `[[dem.materials]]` config.
- **`DemAtomInsertPlugin`** — Particle insertion from `[[particles.insert]]`: random
  placement (with overlap checking), rate-based trickle insertion, or file-based loading
  (CSV, LAMMPS dump, LAMMPS data).
  Randomly placed particles of one block are at least 1.1 contact distances apart. Blocks at the
  start keep 0.9995 contact distances from each other, so two blocks can press a pair together
  on purpose; rate blocks of one step keep 1.1. The run stops if an earlier block leaves a block
  at the start no room for all its particles. A block that is too full by itself only warns,
  before the first step, with the requested and the placed number. Across periodic faces, also
  of a sheared box, particles do not overlap, but may be closer than 1.1. Particles from files,
  and those already present when a later stage or a rate block inserts, are not checked.
  Particles outside the box are dropped, also in a periodic box; a warning gives their number,
  for a `rate` block once.
- **`RadiusSpec`** — Fixed radius or statistical distribution (uniform, gaussian, lognormal,
  discrete).

## Key types and plugins

| Item | Kind | Role |
|------|------|------|
| `DemAtomPlugin` | Plugin | Registers `DemAtom`, builds `MaterialTable`, sets `Atom::ntypes` |
| `DemAtomInsertPlugin` | Plugin | Setup + runtime systems for random/rate/file insertion |
| `DemAtom` | AtomData | Per-atom radius, density, `inv_inertia`, `quaternion`, `omega`, `ang_mom`, `torque`, `body_id` |
| `MaterialTable` | Resource | Per-material + per-pair (`*_ij`) precomputed contact properties |
| `MaterialConfig` / `DemConfig` | Config | Deserialized `[[dem.materials]]` / `[dem]` |
| `InsertConfig` / `ParticlesConfig` | Config | Deserialized `[[particles.insert]]` / `[particles]` |
| `RadiusSpec` / `RadiusDistribution` | Config | Fixed value or sampled radius distribution |
| `same_body(dem, i, j)` | fn | True when atoms `i` and `j` share a rigid body |

## Automatic timestep

Without `dt` in `[[run]]`, each stage takes the smallest of these steps and prints which one it
is when it is not the first:

- 15% of the Rayleigh time of the smallest particle that is present or that a `rate` block can
  add;
- a fifth of the stability limit of Hooke contacts (six per particle, stiffest registered
  material, so walls are included), of rolling and twisting springs, of bonds, and of
  `[[viscous]]` damping;
- in the first stage of a resumed run, the step of the checkpoint.

A warning says when a limit cannot be known: no particle exists yet, or a Gaussian `rate` radius
reaches zero. The step does not know forces from your own systems, or the speed of impacts. Set
`dt` for soft adhesive particles below about 0.1 mm, whose adhesion it does not resolve, and for
fast impacts between soft particles: a pair of 5 cm spheres of 10 MPa gains up to 6% energy at a
closing speed of 20 m/s and 12% at 30 m/s.

The Rayleigh time alone is not enough next to stiffer springs or smaller particles. Largest speed
at the end of runs with 5 cm spheres of 10 MPa, whose Rayleigh limit is 0.64 ms:

| Case | Rayleigh limit alone | Automatic step |
|---|---|---|
| 150 spheres at 2 m/s, Hertz contacts only | 6.3 m/s | 6.3 m/s (0.64 ms) |
| Chain of 8, bond modulus 1e8 Pa | 17 000 m/s | 0.012 m/s (0.054 ms) |
| Chain of 8, bond modulus 1e9 Pa | 180 000 m/s | 0.008 m/s (0.017 ms) |
| 150 spheres at 2 m/s, Hooke `kn` = 1e7 N/m | 11 000 m/s | 5.8 m/s (0.042 ms) |
| 150 spheres at 2 m/s, Hooke `kn` = 1e8 N/m | 110 000 m/s | 6.6 m/s (0.013 ms) |
| 100 spheres of 5 mm from a `rate` block | 50 m/s | 2.8 m/s (0.064 ms) |
| 100 spheres of 1 mm from a `rate` block | 2 700 m/s, 20 lost | 1.9 m/s (0.013 ms) |

## Restart

A checkpoint records the steps done and how many particles each `rate` block has added, so a
resumed run inserts exactly what the uninterrupted run would. A block is recognized by its
material, radius, density, region, velocity, seed and `rate_start`; one that the checkpoint does
not know starts with 0 particles. Blocks that agree in all of these are told apart by their
order, and a warning says so. After blocks are reordered or removed the counts are right, but
the positions change, because the random numbers depend on the place of a block in the file.
Checkpoints without the record still load: a block with a `rate_limit` then continues with the
count that its rate and interval give, and a warning says so.

Add `DemAtomInsertPlugin` after the plugin that loads the checkpoint (`PrintPlugin`, part of
`CorePlugins`); a restart in the other order is an error.

## TOML configuration

```toml
[dem]
contact_model = "hertz"        # "hertz" (default) or "hooke"
adhesion_model = "jkr"         # "jkr" (default) or "dmt", used when surface_energy > 0
rolling_model = "constant"     # "constant" (default) or "sds"
twisting_model = "constant"    # "constant" (default) or "sds"

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e9
poisson_ratio = 0.3
restitution = 0.95
friction = 0.4                 # default 0.4
# rolling_friction = 0.1       # default 0.0 (disabled)
# cohesion_energy = 0.05       # SJKR cohesion, J/m² (default 0.0)
# surface_energy = 0.05        # JKR/DMT adhesion, J/m² (default 0.0; mutually exclusive with cohesion_energy)
# twisting_friction = 0.0
# kn = 0.0 / kt = 0.0          # Hooke stiffnesses (0 = use Hertz/Mindlin)

[[particles.insert]]
material = "glass"             # must match a [[dem.materials]] name
count = 100
radius = 0.001                 # or a distribution table
density = 2500.0
```

## Usage

```rust
use dirt_atom::{Elastic, Friction, Material, MaterialTable};

let mut table = MaterialTable::new();
let glass = table.add(Material::new("glass", Elastic::new(8.7e9, 0.3, 0.95))
    .with_friction(Friction { sliding: 0.4, rolling: 0.1, twisting: 0.0 }))?;
let steel = table.add(Material::new("steel", Elastic::new(200e9, 0.28, 0.8))
    .with_friction(Friction { sliding: 0.3, rolling: 0.05, twisting: 0.0 }))?;
table.build_pair_tables();

// Per-pair properties indexed as table_ij[i][j]:
let friction = table.friction_ij[glass.index()][steel.index()];
let e_eff = table.e_eff_ij[glass.index()][steel.index()];
```

Per-pair tables are mixed with **geometric mean** (friction, restitution, rolling/twisting
friction, cohesion/surface energy, SDS damping), **harmonic mean** (Hooke and SDS stiffnesses),
and **effective-modulus** formulas for Hertz (`E*`) and Mindlin (`G*`).

## License

MIT OR Apache-2.0
