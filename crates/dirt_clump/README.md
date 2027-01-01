# dirt_clump

Multisphere/clump rigid body composites for non-spherical DEM particles.

## What it does

A **clump** is a rigid body composed of multiple overlapping spheres. Each sub-sphere
participates in normal contact detection as an ordinary atom, but its forces are
aggregated onto a rigid body that integrates translational and rotational
(Euler-equation) dynamics. Sub-sphere positions, velocities, and angular velocities
are then derived from the body's state each step.

There is **no phantom parent atom**: body state lives in the `MultisphereBodyStore`
resource, and each sub-sphere atom references its body through `body_id` in `ClumpAtom`.
The inertia tensor is computed analytically (parallel axis theorem) for non-overlapping
spheres or by Monte Carlo for overlapping ones, then diagonalized into principal moments
and a principal-axes quaternion. The plugin also handles ghost-cutoff extension, body
exchange across MPI ranks, and periodic-boundary wrapping of body centers of mass.

## Contact-exclusion contract

Sub-spheres of the same body are rigid relative to each other and must not
generate contact forces between themselves. This crate does not pre-filter the
neighbor list; **every force plugin that walks the neighbor list must skip
same-body pairs**.

The one exclusion predicate is `dirt_atom::same_body(dem, i, j)`, over
`DemAtom::body_id`. `insert_clump` writes each sub-sphere's clump id into both
`ClumpAtom::body_id` (which this crate's integration systems read) and
`DemAtom::body_id` (the exclusion mirror), so a force plugin can test the
predicate without depending on `dirt_clump` — `dirt_granular` does not depend on
it, and must not have to:

```rust,ignore
if dirt_atom::same_body(&dem, i, j) {
    continue; // sub-spheres of one rigid body do not interact
}
```

It is `true` only when both atoms have a non-zero `body_id` and the ids match.
The `dirt_granular` contact kernels already honor this; custom force plugins must
too, or rigid bodies will self-repel and explode.

## Rigid-body integration

Body dynamics follow LIGGGHTS's `FixMultisphere` (the helper names
`angmom_to_omega`, `richardson`, `vecquat` are mirrored):

- **Angular momentum is the state.** The body stores space-frame `angmom`,
  half-kicks it with the torque (`L += ½ dt τ`), and *derives* angular velocity
  `omega` from it via `angmom_to_omega`. `omega` is never integrated directly —
  this stays stable for the asymmetric inertia of non-spherical clumps.
- **Richardson quaternion update.** The orientation is advanced with one full
  step and two half-steps and extrapolated `q ← 2 q_half − q_full` for
  second-order accuracy, then renormalized.
- **Two quaternions.** `quaternion` is **body → space** (live orientation,
  integrated each step); `principal_axes` is a fixed **body → principal**
  rotation into the frame where the inertia tensor is diagonal. They are
  composed as `quaternion * principal_axes` whenever a principal-frame mapping
  is needed (e.g. inside `angmom_to_omega`).

The overlapping-sphere inertia path uses a **hardcoded 100 000 Monte-Carlo
samples**. The default sampler derives a deterministic seed from the clump
definition, density, and sample count; use the seeded helper when a caller needs
to choose the sampling stream. Sub-sphere atoms share the resulting body mass in
proportion to their volume, so their masses sum to it. The scalar helper `compute_clump_inertia` is
**legacy** (trace/3 only) and is not used by the integrator — prefer the
full-tensor functions.

## Forces from fixes

Forces are collected from the sub-spheres in `PreFinalIntegration`, so a system that
changes `Atom::force` of a sub-sphere acts on the clump if it runs in `PostForce` or
earlier.

## Leaving the box

Like a sphere, a clump leaves through a non-periodic face when its centre does. The body
and all its sub-spheres are then removed together, at the next rebuild of the neighbor
list. Sub-spheres may lie outside the box while the centre of mass is inside.

The body and all sub-spheres of a clump are always on the same rank. If code of your own removes
single sub-spheres or only the body, the run stops with a message that names the clump.

## Restart

A checkpoint holds the full state of every body, so a resumed run continues the
uninterrupted one. The checkpoint decides which clumps exist: `[[clump.insert]]` is
ignored when one is loaded. Checkpoints of clumps from versions that did not save the
bodies are refused; those without clumps still load.

Add `ClumpPlugin` after the plugin that loads the checkpoint (`PrintPlugin`, part of
`CorePlugins`); a restart in the other order is an error.

## Gravity

Gravity acts on a clump as its total weight at the centre of mass, with no torque,
for any sphere sizes and overlap. Each sub-sphere's force still includes its share of
the weight, so per-atom fixes apply to it: freezing every sub-sphere holds a clump at rest,
and freezing some removes only their shares. The rest still acts at the centre of mass.

## Shear

When a Lees–Edwards shear starts, each clump gets the velocity of the flow at its center of mass,
as spheres do. It gets no spin. A later stage adds only the change of the shear rate. A clump whose
spheres are all frozen or pinned stays where it is. Like a sphere, a clump that `insert_clump` adds
after the start of the shear does not get the profile. A run resumed during a shear or a
change of the box size continues it.

## Contact damping

Contact damping uses the mass of the whole body for every sphere of a clump, against other
particles and all walls, whether or not the spheres overlap. An impact through the centre of
mass on one sphere therefore has the restitution of a single sphere with the mass and contact
radius of that body. Two kinds of impact lose more energy than that:

- **Off centre.** The clump also turns, so the mass that resists the contact is smaller than
  the body mass.
- **On several spheres at once.** Each contact is damped with the whole mass. Two equal spheres
  that land together are damped √2 times too strongly.

With Hertz contact, `restitution = 0.6` and a wall, a dimer of separate spheres rebounds at
0.717 on one sphere, as a single sphere does, at 0.676 when tilted by 45° (at the contact), and
at 0.633 when it lands flat. LAMMPS gives the same values: `pair_style granular` and
`fix wall/gran` also replace the mass of a particle in a rigid body by the mass of the body
([`pair_granular.cpp`](https://github.com/lammps/lammps/blob/stable_22Jul2025/src/GRANULAR/pair_granular.cpp),
[fix wall/gran](https://docs.lammps.org/fix_wall_gran.html)).

Type-C rolling damping (`rolling_model = "type_c"`, between particles only) takes its rolling
inertia `7/5 M r²` from the body mass `M` and the sphere radius `r`. `rolling_damping` therefore
acts between two clumps, which earlier versions left undamped, and a contact with a single
sphere counts the inertia of both. This is not the clump's real inertia about the contact, so
the damping ratio is approximate. For a compact clump of seven spheres it is about 2.1 times
smaller than `rolling_damping`. LAMMPS has no Type-C model to compare with.

`Atom::mass` remains the share of each sphere. The body mass is in the per-atom column
`dirt_atom::BodyMass`; custom contact forces should take their damping mass from
`dirt_atom::damping_mass` or `dirt_atom::reduced_damping_mass`. Bond damping and the automatic
timestep do not use the body mass.

## Example

A minimal end-to-end run — drop dimer clumps into a box under gravity — is in
`examples/clump_dimer_drop/`:

```bash
cargo run --release --example clump_dimer_drop --no-default-features -- \
    examples/clump_dimer_drop/config.toml
```

## Key types

| Item | Role |
| --- | --- |
| `ClumpPlugin` | Registers clump data, resources, and all integration/aggregation systems. Depends on `dirt_atom::DemAtomPlugin`. |
| `ClumpDef` / `ClumpSphereConfig` | A clump type and its constituent spheres (body-frame offset + radius). |
| `ClumpInsertConfig` / `ClumpTopConfig` | `[clump.insert]` and top-level `[clump]` TOML config. |
| `ClumpAtom` | Per-atom data: `body_id` and body-frame `body_offset`. |
| `ClumpRegistry` | Runtime registry of loaded clump definitions. |
| `MultisphereBody` / `MultisphereBodyStore` | Rigid body state and the resource that owns all bodies (with an O(1) ID→index map). |

Public helpers include `insert_clump`, `compute_inertia_tensor_analytical`,
`compute_inertia_tensor_montecarlo`, `diagonalize_inertia`, `quat_rotate`, `cross`,
and `is_body_atom`. The contact-exclusion predicate is `dirt_atom::same_body`, not
a `dirt_clump` function — see *Contact-exclusion contract* above.

## Configuration

Clumps live under the top-level `[clump]` TOML section, separate from `[dem]`
(which uses `deny_unknown_fields`). Define clump types under `[[clump.definitions]]`
and insert them with `[[clump.insert]]`:

```toml
[[clump.definitions]]
name = "dimer"
spheres = [
    { offset = [-0.0003, 0.0, 0.0], radius = 0.001 },
    { offset = [0.0003, 0.0, 0.0], radius = 0.001 },
]

[[clump.insert]]
definition = "dimer"
count = 100
density = 2500.0
material = "glass"          # must match a [[dem.materials]] entry
velocity = 0.5             # optional: each component uniform in [-v, +v]; 0 = at rest
region = { type = "block", min = [0.001, 0.001, 0.001], max = [0.019, 0.019, 0.019] }
```

Each clump is placed so that its bounding sphere is clear of all other particles, and of the
bounding spheres of the clumps of its block with a margin of 5%. Across periodic faces only the
spheres themselves are compared: they do not overlap, but may come close to contact.

A clump that could overlap its own image, because it is longer than a periodic box, stops the
run. With `random_orientation` its full length must fit along every periodic axis. Clumps added
by your own code with `insert_clump`, and a box that shrinks later, are not checked.

Clumps whose centre lies beyond a fixed face are dropped, and a block may be too full for all its
clumps. A warning before the first step gives the numbers.

## Usage

```rust
use dirt_clump::ClumpPlugin;
use grass_app::App;

let mut app = App::new();
app.add_plugin(ClumpPlugin);
// ... add dirt_atom, contact, materials, etc.
app.run();
```

The plugin loads definitions from `[clump]`, inserts clumps from `[[clump.insert]]`,
aggregates sub-sphere forces/torques onto bodies, integrates the bodies, and
reconstructs sub-sphere kinematics each step.

## License

MIT OR Apache-2.0
