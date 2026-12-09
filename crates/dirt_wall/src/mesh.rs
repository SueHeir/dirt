//! STL/BVH triangle-mesh wall geometry, rigid-body motion, and reaction telemetry.
//!
//! Provides LIGGGHTS `fix mesh/surface` + `fix move/mesh` parity for `dirt_wall`
//! backed by `field_geom`'s zero-dependency STL loader, SAH AABB BVH, and
//! watertight signed-distance-field (`MeshSdf`) evaluator.
//!
//! # Rigid-body kinematics without BVH rebuilds
//!
//! The underlying [`MeshSdf`] is built once in mesh-local coordinates. At each
//! timestep [`WallMesh::advance_motion`] updates the rigid-body pose
//! `(translation, rotation, linear_velocity, angular_velocity)` and world-space
//! AABB. Particle queries transform each particle center into mesh-local space
//! (`p_local = pivot + R^T (p_world - pivot - T)`), run the allocation-free BVH
//! query, and map the contact point and normal back to world space.

use std::fmt;
use std::path::Path;

use field_geom::{read_stl_file, Aabb, MeshSdf, MeshSdfError, SignMethod, StlError, TriangleMesh};

/// Error returned when loading or constructing a [`WallMesh`].
#[derive(Debug)]
pub enum WallMeshError {
    /// Failed to read or parse the STL file.
    Stl(StlError),
    /// Failed to build the BVH / SDF (e.g., empty mesh).
    Sdf(MeshSdfError),
    /// Invalid mesh wall parameter (e.g., non-positive scale or zero rotation axis).
    InvalidParameter(String),
}

impl fmt::Display for WallMeshError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            WallMeshError::Stl(e) => write!(f, "STL load error: {e}"),
            WallMeshError::Sdf(e) => write!(f, "Mesh SDF build error: {e}"),
            WallMeshError::InvalidParameter(msg) => write!(f, "invalid mesh wall parameter: {msg}"),
        }
    }
}

impl std::error::Error for WallMeshError {}

impl From<StlError> for WallMeshError {
    fn from(e: StlError) -> Self {
        WallMeshError::Stl(e)
    }
}

impl From<MeshSdfError> for WallMeshError {
    fn from(e: MeshSdfError) -> Self {
        WallMeshError::Sdf(e)
    }
}

/// How contact distance and normal orientation are evaluated on a [`WallMesh`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeshSurfaceMode {
    /// Watertight signed-distance surface using [`MeshSdf::query`].
    ///
    /// - `inside = false` (default): particles live **outside** the closed solid
    ///   (e.g., colliding with a blade, baffle, or exterior shell); contact normal
    ///   points outward (`+∇φ`).
    /// - `inside = true`: particles live **inside** the closed cavity (e.g.,
    ///   confined inside a drum, cylinder, sphere, or closed conical hopper);
    ///   contact normal points inward (`-∇φ`).
    Signed {
        /// Whether particles live inside the closed surface.
        inside: bool,
    },
    /// Thin open double-sided sheet using unsigned BVH closest-point distance.
    ///
    /// Particles approaching from either side of the surface are repelled along
    /// the vector from the closest point on the mesh toward the particle center.
    /// Useful for zero-thickness open blades, chutes, or open hoppers.
    TwoSided,
}

impl Default for MeshSurfaceMode {
    fn default() -> Self {
        MeshSurfaceMode::Signed { inside: false }
    }
}

/// Rigid-body motion mode for a [`WallMesh`] (LIGGGHTS `fix move/mesh` parity).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MeshMotion {
    /// Mesh does not move (default).
    Static,
    /// Constant linear translation velocity `[vx, vy, vz]` (m/s).
    Translate {
        /// Constant translational velocity `[vx, vy, vz]` (m/s).
        velocity: [f64; 3],
    },
    /// Sinusoidal translation `T(t) = amplitude * sin(2π * frequency * t)`.
    Oscillate {
        /// Peak displacement vector `[ax, ay, az]` (m).
        amplitude: [f64; 3],
        /// Oscillation frequency (Hz).
        frequency: f64,
    },
    /// Constant angular velocity rotation about `origin` and unit `axis`.
    Rotate {
        /// Point on the rotation axis in mesh-local coordinates `[x, y, z]` (m).
        origin: [f64; 3],
        /// Unit rotation axis direction `[ax, ay, az]`.
        axis: [f64; 3],
        /// Constant angular speed `ω` (rad/s, right-hand rule about `axis`).
        omega: f64,
    },
    /// Simultaneous constant linear translation and constant-speed rotation.
    TranslateRotate {
        /// Constant translational velocity `[vx, vy, vz]` (m/s).
        velocity: [f64; 3],
        /// Point on the rotation axis in mesh-local coordinates `[x, y, z]` (m).
        origin: [f64; 3],
        /// Unit rotation axis direction `[ax, ay, az]`.
        axis: [f64; 3],
        /// Constant angular speed `ω` (rad/s, right-hand rule about `axis`).
        omega: f64,
    },
}

/// Per-mesh reaction force and torque telemetry for one timestep.
///
/// Follows Newton's 3rd law: `force` is the total force exerted **by particles
/// on the mesh** (`Σ (-F_on_particle)`), and `torque` is the total reaction
/// torque exerted **by particles on the mesh** about the mesh's world torque
/// reference point (`Σ ((c_i - p_ref) × (-F_on_particle) - τ_roll - τ_twist)`).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct MeshTelemetry {
    /// Total reaction force exerted by particles on the mesh `[Fx, Fy, Fz]` (N).
    pub force: [f64; 3],
    /// Total reaction torque exerted by particles on the mesh `[Tx, Ty, Tz]` (N·m).
    pub torque: [f64; 3],
    /// Sum of scalar normal contact forces `Σ f_n` (N).
    pub normal_force_sum: f64,
    /// Number of active particle–mesh contacts this step.
    pub contact_count: u64,
}

impl MeshTelemetry {
    /// Zero all accumulators.
    #[inline]
    pub fn reset(&mut self) {
        self.force = [0.0; 3];
        self.torque = [0.0; 3];
        self.normal_force_sum = 0.0;
        self.contact_count = 0;
    }

    /// Accumulate one particle's reaction onto the mesh.
    ///
    /// `force_on_particle` is `F_n + F_t`; `couple_on_particle` is `τ_roll + τ_twist`;
    /// `lever` is `contact_point - world_torque_origin`.
    #[inline]
    pub fn record_contact(
        &mut self,
        f_n: f64,
        force_on_particle: [f64; 3],
        couple_on_particle: [f64; 3],
        lever: [f64; 3],
    ) {
        let f_on_mesh = [
            -force_on_particle[0],
            -force_on_particle[1],
            -force_on_particle[2],
        ];
        let r_x_f = cross3(lever, f_on_mesh);
        self.force[0] += f_on_mesh[0];
        self.force[1] += f_on_mesh[1];
        self.force[2] += f_on_mesh[2];
        self.torque[0] += r_x_f[0] - couple_on_particle[0];
        self.torque[1] += r_x_f[1] - couple_on_particle[1];
        self.torque[2] += r_x_f[2] - couple_on_particle[2];
        self.normal_force_sum += f_n;
        self.contact_count += 1;
    }
}

/// Geometry and kinematics result for a single particle–mesh contact.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MeshContact {
    /// Clamped contact overlap `min(radius - gap, 0.5 * radius) > 0` (m).
    pub delta: f64,
    /// Unit contact normal in world coordinates pointing from wall toward particle.
    pub normal: [f64; 3],
    /// Contact point on the mesh surface in world coordinates (m).
    pub contact_point: [f64; 3],
    /// Instantaneous mesh surface velocity at `contact_point` in world coordinates (m/s).
    pub wall_velocity: [f64; 3],
    /// Original triangle index in the source [`TriangleMesh`].
    pub triangle_index: usize,
}

/// Runtime representation of an arbitrary STL/BVH triangle-mesh wall.
///
/// Supports static, translating, oscillating, rotating, and combined
/// translating+rotating rigid-body motion without rebuilding the BVH, plus
/// per-mesh reaction force and torque telemetry.
pub struct WallMesh {
    /// BVH-accelerated signed-distance-field evaluator in mesh-local coordinates.
    pub sdf: MeshSdf,
    /// Surface contact mode (signed watertight SDF or two-sided thin shell).
    pub surface_mode: MeshSurfaceMode,
    /// Index into `MaterialTable` for this wall's material properties.
    pub material_index: usize,
    /// Optional name for runtime enable/disable and telemetry lookup.
    pub name: Option<String>,
    /// Rigid-body motion mode.
    pub motion: MeshMotion,
    /// Rotation pivot in mesh-local coordinates (m).
    pub pivot: [f64; 3],
    /// Reaction torque reference point in mesh-local coordinates (m).
    pub torque_origin: [f64; 3],
    /// Accumulated rigid-body translation in world coordinates (m).
    pub translation: [f64; 3],
    /// Current 3×3 orthogonal rotation matrix `R` (row-major, local -> world).
    pub rotation: [[f64; 3]; 3],
    /// Accumulated rotation angle (rad).
    pub angle: f64,
    /// Current translational velocity `[vx, vy, vz]` (m/s).
    pub linear_velocity: [f64; 3],
    /// Current angular velocity vector `[wx, wy, wz]` (rad/s).
    pub angular_velocity: [f64; 3],
    /// Tight world-space AABB enclosing the transformed mesh for broad-phase culling.
    pub world_bounds: Aabb,
    /// Rank-local accumulated scalar normal contact force this timestep (N).
    pub force_accumulator: f64,
    /// Rank-local reaction force/torque telemetry accumulated in `wall_contact_force`.
    pub local_telemetry: MeshTelemetry,
    /// Global reaction force/torque telemetry (MPI-reduced in `PostForce`, or equal
    /// to `local_telemetry` on single-rank / standalone runs).
    pub telemetry: MeshTelemetry,
    /// Wall temperature in K (`None` = no wall heat transfer).
    pub temperature: Option<f64>,
}

impl WallMesh {
    /// Construct a static [`WallMesh`] from a prebuilt [`MeshSdf`].
    pub fn from_sdf(sdf: MeshSdf, material_index: usize) -> Self {
        let world_bounds = sdf.bounds();
        Self {
            sdf,
            surface_mode: MeshSurfaceMode::default(),
            material_index,
            name: None,
            motion: MeshMotion::Static,
            pivot: [0.0; 3],
            torque_origin: [0.0; 3],
            translation: [0.0; 3],
            rotation: IDENTITY_MAT3,
            angle: 0.0,
            linear_velocity: [0.0; 3],
            angular_velocity: [0.0; 3],
            world_bounds,
            force_accumulator: 0.0,
            local_telemetry: MeshTelemetry::default(),
            telemetry: MeshTelemetry::default(),
            temperature: None,
        }
    }

    /// Construct a static [`WallMesh`] from a [`TriangleMesh`] using
    /// [`SignMethod::Pseudonormal`].
    pub fn from_mesh(mesh: &TriangleMesh, material_index: usize) -> Result<Self, MeshSdfError> {
        let sdf = MeshSdf::from_mesh(mesh)?;
        Ok(Self::from_sdf(sdf, material_index))
    }

    /// Construct a static [`WallMesh`] from a [`TriangleMesh`] with an explicit
    /// [`SignMethod`].
    pub fn from_mesh_with_sign_method(
        mesh: &TriangleMesh,
        material_index: usize,
        sign_method: SignMethod,
    ) -> Result<Self, MeshSdfError> {
        let sdf = MeshSdf::from_mesh_with_sign_method(mesh, sign_method)?;
        Ok(Self::from_sdf(sdf, material_index))
    }

    /// Load an ASCII or binary STL file, apply optional uniform `scale`,
    /// static `offset`, and vertex `weld_tolerance`, and build a [`WallMesh`].
    pub fn from_stl_file(
        path: impl AsRef<Path>,
        material_index: usize,
        scale: f64,
        offset: [f64; 3],
        weld_tolerance: f64,
        sign_method: SignMethod,
    ) -> Result<Self, WallMeshError> {
        if !scale.is_finite() || scale <= 0.0 {
            return Err(WallMeshError::InvalidParameter(format!(
                "scale must be finite and > 0, got {scale}"
            )));
        }
        let mut mesh = read_stl_file(path)?;
        if (scale - 1.0).abs() > 0.0 {
            mesh.scale(scale);
        }
        if offset != [0.0; 3] {
            mesh.translate(offset);
        }
        if weld_tolerance > 0.0 {
            let tris: Vec<[[f64; 3]; 3]> = (0..mesh.triangle_count())
                .map(|ti| mesh.triangle_vertices(ti))
                .collect();
            mesh = TriangleMesh::from_triangles_welded(&tris, weld_tolerance);
        }
        let sdf = MeshSdf::from_mesh_with_sign_method(&mesh, sign_method)?;
        Ok(Self::from_sdf(sdf, material_index))
    }

    /// Set the optional wall name for runtime enable/disable and telemetry lookup.
    pub fn with_name(mut self, name: impl Into<String>) -> Self {
        self.name = Some(name.into());
        self
    }

    /// Set whether particles live inside (`true`) or outside (`false`) the closed
    /// signed-distance mesh.
    pub fn with_inside(mut self, inside: bool) -> Self {
        self.surface_mode = MeshSurfaceMode::Signed { inside };
        self
    }

    /// Set the surface contact mode (signed SDF or two-sided thin shell).
    pub fn with_surface_mode(mut self, mode: MeshSurfaceMode) -> Self {
        self.surface_mode = mode;
        self
    }

    /// Configure rigid-body motion on this mesh wall.
    ///
    /// Also initializes `pivot`, `linear_velocity`, and `angular_velocity` so
    /// single-step contact evaluations at `t = 0` immediately observe the wall's
    /// instantaneous velocity. If `torque_origin` has not been customized away
    /// from `[0, 0, 0]`, rotating motions set `torque_origin = origin`.
    pub fn with_motion(mut self, motion: MeshMotion) -> Self {
        match motion {
            MeshMotion::Static => {
                self.linear_velocity = [0.0; 3];
                self.angular_velocity = [0.0; 3];
            }
            MeshMotion::Translate { velocity } => {
                self.linear_velocity = velocity;
                self.angular_velocity = [0.0; 3];
            }
            MeshMotion::Oscillate {
                amplitude,
                frequency,
            } => {
                let w = 2.0 * std::f64::consts::PI * frequency;
                self.linear_velocity = [amplitude[0] * w, amplitude[1] * w, amplitude[2] * w];
                self.angular_velocity = [0.0; 3];
            }
            MeshMotion::Rotate {
                origin,
                axis,
                omega,
            } => {
                let unit_axis = normalize_or_z(axis);
                self.pivot = origin;
                if self.torque_origin == [0.0; 3] {
                    self.torque_origin = origin;
                }
                self.linear_velocity = [0.0; 3];
                self.angular_velocity = [
                    unit_axis[0] * omega,
                    unit_axis[1] * omega,
                    unit_axis[2] * omega,
                ];
                self.motion = MeshMotion::Rotate {
                    origin,
                    axis: unit_axis,
                    omega,
                };
                self.update_world_bounds();
                return self;
            }
            MeshMotion::TranslateRotate {
                velocity,
                origin,
                axis,
                omega,
            } => {
                let unit_axis = normalize_or_z(axis);
                self.pivot = origin;
                if self.torque_origin == [0.0; 3] {
                    self.torque_origin = origin;
                }
                self.linear_velocity = velocity;
                self.angular_velocity = [
                    unit_axis[0] * omega,
                    unit_axis[1] * omega,
                    unit_axis[2] * omega,
                ];
                self.motion = MeshMotion::TranslateRotate {
                    velocity,
                    origin,
                    axis: unit_axis,
                    omega,
                };
                self.update_world_bounds();
                return self;
            }
        }
        self.motion = motion;
        self.update_world_bounds();
        self
    }

    /// Set the local-space reference point for reaction torque telemetry.
    pub fn with_torque_origin(mut self, origin: [f64; 3]) -> Self {
        self.torque_origin = origin;
        self
    }

    /// Set the wall temperature (K).
    pub fn with_temperature(mut self, temperature: f64) -> Self {
        self.temperature = Some(temperature);
        self
    }

    /// Advance the rigid-body pose by one timestep `dt` from elapsed time `time`.
    pub fn advance_motion(&mut self, time: f64, dt: f64) {
        match self.motion {
            MeshMotion::Static => return,
            MeshMotion::Translate { velocity } => {
                self.linear_velocity = velocity;
                self.angular_velocity = [0.0; 3];
                self.translation[0] += velocity[0] * dt;
                self.translation[1] += velocity[1] * dt;
                self.translation[2] += velocity[2] * dt;
            }
            MeshMotion::Oscillate {
                amplitude,
                frequency,
            } => {
                let w = 2.0 * std::f64::consts::PI * frequency;
                let phase = w * (time + dt);
                let s = phase.sin();
                let c = phase.cos();
                self.translation = [amplitude[0] * s, amplitude[1] * s, amplitude[2] * s];
                self.linear_velocity = [
                    amplitude[0] * w * c,
                    amplitude[1] * w * c,
                    amplitude[2] * w * c,
                ];
                self.angular_velocity = [0.0; 3];
            }
            MeshMotion::Rotate {
                origin,
                axis,
                omega,
            } => {
                self.pivot = origin;
                self.angle += omega * dt;
                self.rotation = rodrigues_matrix(axis, self.angle);
                self.linear_velocity = [0.0; 3];
                self.angular_velocity = [axis[0] * omega, axis[1] * omega, axis[2] * omega];
            }
            MeshMotion::TranslateRotate {
                velocity,
                origin,
                axis,
                omega,
            } => {
                self.pivot = origin;
                self.translation[0] += velocity[0] * dt;
                self.translation[1] += velocity[1] * dt;
                self.translation[2] += velocity[2] * dt;
                self.angle += omega * dt;
                self.rotation = rodrigues_matrix(axis, self.angle);
                self.linear_velocity = velocity;
                self.angular_velocity = [axis[0] * omega, axis[1] * omega, axis[2] * omega];
            }
        }
        self.update_world_bounds();
    }

    /// Transform a world-space point into mesh-local coordinates.
    #[inline]
    pub fn world_to_local(&self, p: [f64; 3]) -> [f64; 3] {
        let rel = [
            p[0] - self.pivot[0] - self.translation[0],
            p[1] - self.pivot[1] - self.translation[1],
            p[2] - self.pivot[2] - self.translation[2],
        ];
        let rot = mat3_transpose_mul_vec(self.rotation, rel);
        [
            self.pivot[0] + rot[0],
            self.pivot[1] + rot[1],
            self.pivot[2] + rot[2],
        ]
    }

    /// Transform a mesh-local point into world coordinates.
    #[inline]
    pub fn local_to_world(&self, p: [f64; 3]) -> [f64; 3] {
        let rel = [
            p[0] - self.pivot[0],
            p[1] - self.pivot[1],
            p[2] - self.pivot[2],
        ];
        let rot = mat3_mul_vec(self.rotation, rel);
        [
            self.translation[0] + self.pivot[0] + rot[0],
            self.translation[1] + self.pivot[1] + rot[1],
            self.translation[2] + self.pivot[2] + rot[2],
        ]
    }

    /// Rotate a direction vector from mesh-local coordinates into world coordinates.
    #[inline]
    pub fn rotate_vec_to_world(&self, v: [f64; 3]) -> [f64; 3] {
        mat3_mul_vec(self.rotation, v)
    }

    /// Instantaneous world-space pivot point (`pivot + translation`).
    #[inline]
    pub fn world_pivot(&self) -> [f64; 3] {
        [
            self.pivot[0] + self.translation[0],
            self.pivot[1] + self.translation[1],
            self.pivot[2] + self.translation[2],
        ]
    }

    /// Instantaneous world-space reaction torque reference point.
    #[inline]
    pub fn world_torque_origin(&self) -> [f64; 3] {
        self.local_to_world(self.torque_origin)
    }

    /// Instantaneous velocity of a material point on the mesh at `world_point`.
    #[inline]
    pub fn surface_velocity_at(&self, world_point: [f64; 3]) -> [f64; 3] {
        let wp = self.world_pivot();
        let r = [
            world_point[0] - wp[0],
            world_point[1] - wp[1],
            world_point[2] - wp[2],
        ];
        let wxr = cross3(self.angular_velocity, r);
        [
            self.linear_velocity[0] + wxr[0],
            self.linear_velocity[1] + wxr[1],
            self.linear_velocity[2] + wxr[2],
        ]
    }

    /// Recompute `world_bounds` by transforming the 8 corners of the local BVH AABB.
    pub fn update_world_bounds(&mut self) {
        let b = self.sdf.bounds();
        let xs = [b.min[0], b.max[0]];
        let ys = [b.min[1], b.max[1]];
        let zs = [b.min[2], b.max[2]];
        let mut wb = Aabb::empty();
        for &x in &xs {
            for &y in &ys {
                for &z in &zs {
                    wb.expand_point(self.local_to_world([x, y, z]));
                }
            }
        }
        self.world_bounds = wb;
    }

    /// Query contact geometry and wall surface kinematics for a sphere at
    /// `world_pos` with radius `particle_radius`.
    ///
    /// Returns `None` when the particle does not overlap the mesh surface.
    #[inline]
    pub fn query_contact(&self, world_pos: [f64; 3], particle_radius: f64) -> Option<MeshContact> {
        // Broad-phase AABB reject for exterior solids and two-sided thin shells.
        // For interior cavities (`inside = true`), particles live inside the AABB
        // and any particle that penetrates past the wall must still be pushed back.
        if !matches!(self.surface_mode, MeshSurfaceMode::Signed { inside: true })
            && self.world_bounds.distance_sq_to_point(world_pos)
                > particle_radius * particle_radius
        {
            return None;
        }

        let local_pos = self.world_to_local(world_pos);

        let (delta, local_normal, local_closest, triangle_index) = match self.surface_mode {
            MeshSurfaceMode::Signed { inside } => {
                let q = self.sdf.query(local_pos);
                let gap = if inside {
                    -q.signed_distance
                } else {
                    q.signed_distance
                };
                let delta = particle_radius - gap;
                if delta <= 0.0 {
                    return None;
                }
                let local_normal = if inside {
                    [-q.normal[0], -q.normal[1], -q.normal[2]]
                } else {
                    q.normal
                };
                (
                    delta.min(0.5 * particle_radius),
                    local_normal,
                    q.closest_point,
                    q.triangle_index,
                )
            }
            MeshSurfaceMode::TwoSided => {
                let cp = self.sdf.closest_point_info(local_pos);
                let delta = particle_radius - cp.distance;
                if delta <= 0.0 {
                    return None;
                }
                let diff = [
                    local_pos[0] - cp.point[0],
                    local_pos[1] - cp.point[1],
                    local_pos[2] - cp.point[2],
                ];
                let d = (diff[0] * diff[0] + diff[1] * diff[1] + diff[2] * diff[2]).sqrt();
                let local_normal = if d > 1e-15 {
                    [diff[0] / d, diff[1] / d, diff[2] / d]
                } else {
                    self.sdf.query(local_pos).normal
                };
                (
                    delta.min(0.5 * particle_radius),
                    local_normal,
                    cp.point,
                    cp.triangle_index,
                )
            }
        };

        let normal = self.rotate_vec_to_world(local_normal);
        let contact_point = self.local_to_world(local_closest);
        let wall_velocity = self.surface_velocity_at(contact_point);

        Some(MeshContact {
            delta,
            normal,
            contact_point,
            wall_velocity,
            triangle_index,
        })
    }
}

/// 3×3 identity matrix.
pub(crate) const IDENTITY_MAT3: [[f64; 3]; 3] = [
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
];

/// Rodrigues rotation matrix for unit axis `a` and angle `theta` (rad).
#[inline]
pub(crate) fn rodrigues_matrix(a: [f64; 3], theta: f64) -> [[f64; 3]; 3] {
    let c = theta.cos();
    let s = theta.sin();
    let t = 1.0 - c;
    let [x, y, z] = a;
    [
        [t * x * x + c, t * x * y - s * z, t * x * z + s * y],
        [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
        [t * x * z - s * y, t * y * z + s * x, t * z * z + c],
    ]
}

#[inline]
fn mat3_mul_vec(m: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    ]
}

#[inline]
fn mat3_transpose_mul_vec(m: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    [
        m[0][0] * v[0] + m[1][0] * v[1] + m[2][0] * v[2],
        m[0][1] * v[0] + m[1][1] * v[1] + m[2][1] * v[2],
        m[0][2] * v[0] + m[1][2] * v[1] + m[2][2] * v[2],
    ]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn normalize_or_z(v: [f64; 3]) -> [f64; 3] {
    let mag = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if mag > 1e-15 {
        [v[0] / mag, v[1] / mag, v[2] / mag]
    } else {
        [0.0, 0.0, 1.0]
    }
}
