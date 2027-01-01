# dirt_wall

Wall contact forces for DIRT (DEM) simulations: Hertz normal contact with viscous damping, tangential/rolling/twisting friction, and optional adhesion (JKR, DMT, or SJKR cohesion).

## What it does

Parses `[[wall]]` entries from the TOML config, resolves each wall's material against the `[[dem.materials]]` table, and computes wall–particle contact forces every timestep. Walls have infinite mass and infinite radius, so the effective radius is the particle radius and the reduced mass is the particle mass, or the body mass for a clump sphere. Plane walls can move (constant velocity, sinusoidal oscillation, or servo force-feedback); STL/BVH triangle-mesh walls (`type = "mesh"`) support rigid-body translation, sinusoidal wiggle, rotation, and combined translation+rotation without BVH rebuilds, plus per-mesh MPI-reduced force and torque reaction telemetry; cylinder, sphere, and region walls are static. Walls carry an optional `name` for runtime enable/disable and an optional `temperature` field.

## Friction & adhesion

Wall contacts reuse the same per-pair `MaterialTable` tables as particle–particle contacts (`friction_ij`, `rolling_friction_ij`, `twisting_friction_ij`, `e_eff_ij`, `g_eff_ij`, `beta_ij`), with `R* = particle_radius`.

- **Tangential (Mindlin sliding) friction** and **rolling resistance** (`constant` or `sds`) are applied by **all** wall types. Frictionless walls (`friction = 0`) are byte-for-byte identical to a pure-normal contact.
- **Models that walls do not have** stop the setup: `mdr`, `type_c` rolling, `jkr_full`, and the `hooke` tangential spring. `wall_model_fallback = true` at the top level accepts the simpler wall model instead: Hertz without yield, a constant rolling torque, a simple pull-off on planes, and Mindlin stiffness.
- **Twisting friction** is applied by **all** wall types.
- **Adhesion is asymmetric by geometry:** plane walls support JKR/DMT (`surface_energy`) *and* SJKR cohesion (`cohesion_energy`); cylinder/sphere/region walls support **SJKR cohesion only**. If their material sets `surface_energy > 0`, setup warns that JKR/DMT `surface_energy` is plane-wall-only.
- The optional **`temperature`** field is *stored but never read* by this crate — it is a hook for an external heat-transfer system.

Malformed `[[wall]]` config (bad TOML, unknown cylinder axis, wrong-length `center`, missing region, zero normal) is returned as an `AppError` during fallible plugin setup. The outer runner formats the error and terminates MPI ranks consistently.

## Wall types

| Type (`type =`) | Description |
|------|-------------|
| `"plane"` (default) | Arbitrary-orientation infinite plane with optional XYZ bounding box and motion |
| `"cylinder"` | Axis-aligned cylinder with finite axial bounds and inside/outside modes |
| `"sphere"` | Sphere with inside/outside modes |
| `"region"` | Any `soil_core` `Region` shape used as a wall surface |
| `"mesh"` | Arbitrary binary/ASCII STL triangle mesh via `field_geom` BVH SDF, rigid-body translation/rotation/wiggle, and per-mesh force/torque reaction telemetry |

Plane motion modes: static, constant velocity, sinusoidal oscillation along the normal, and proportional servo (drives velocity toward a target contact force).

## Key types

| Item | Role |
|------|------|
| `WallPlugin` | Registers the `Walls` resource and contact/motion systems; depends on `DemAtomPlugin` |
| `WallDef`, `OscillateDef`, `ServoDef` | TOML config structs |
| `WallPlane`, `WallCylinder`, `WallSphere`, `WallRegion`, `WallMesh` | Runtime wall representations |
| `WallMotion`, `MeshMotion` | Plane and rigid-body mesh motion modes |
| `MeshSurfaceMode`, `MeshTelemetry` | Signed/two-sided mesh contact mode and per-mesh force/torque reaction telemetry |
| `Walls` | Resource holding all walls with per-wall active flags; `deactivate_by_name`, `activate_by_name`, `push_mesh`, `mesh_telemetry_by_name` |
| `wall_move`, `wall_zero_force_accumulators`, `wall_contact_force`, `wall_reduce_mesh_telemetry` | Systems (PreInitialIntegration / PreForce / Force / PostForce) |

## TOML configuration

```toml
# Plane floor at z=0, normal pointing up
[[wall]]
type = "plane"
point_z = 0.0
normal_z = 1.0
material = "glass"     # must match a [[dem.materials]] name
name = "floor"         # optional, for runtime enable/disable

# Cylindrical container (particles confined inside)
[[wall]]
type = "cylinder"
axis = "z"
center = [0.005, 0.005]
radius = 0.004
lo = 0.0
hi = 0.01
inside = true
material = "glass"

# Servo-controlled wall (adjusts velocity to reach target force)
[[wall]]
type = "plane"
point_z = 0.1
normal_z = -1.0
material = "glass"
servo = { target_force = 100.0, max_velocity = 0.1, gain = 0.001 }

# Rotating STL triangle-mesh wall (LIGGGHTS fix mesh/surface + fix move/mesh parity)
[[wall]]
type = "mesh"
file = "drum.stl"
material = "glass"
name = "flighted_drum"
inside = true
rotate = { origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], omega = 4.0 }
```

## Usage

```rust
use dirt_wall::WallPlugin;

app.add_plugins(WallPlugin);
```

`WallPlugin` requires `DemAtomPlugin` (for the `MaterialTable` and `DemAtom` data) to be added first. Walls are then defined entirely through `[[wall]]` TOML entries.

## License

MIT OR Apache-2.0
