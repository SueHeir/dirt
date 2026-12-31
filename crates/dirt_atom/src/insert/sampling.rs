use super::*;

/// Samples one candidate point, treating SOIL's bounded rejection-sampling
/// exhaustion as a rejected insertion attempt.
///
/// A composite region can be structurally valid while its overlap has such a
/// small measure that SOIL exhausts its finite inner rejection budget. No
/// particle can be constructed in that case. The outer insertion loop already
/// has a deterministic attempt limit, so retrying there is the same physical
/// outcome as an overlap rejection: successful draws keep the pre-existing RNG
/// stream and MPI ownership rules, while an exhausted draw cannot panic or
/// terminate just one simulation rank.

pub(super) fn try_sample_insertion_point(
    region: &Region,
    rng: &mut impl rand::Rng,
) -> Option<[f64; 3]> {
    region.random_point_inside(rng).ok()
}

// ── SpatialHash for O(1) overlap checking ───────────────────────────────────

/// Grid-based spatial hash for fast overlap detection during particle insertion.
///
/// Divides space into cubic cells of size `cell_size` (typically ~2× max particle diameter).
/// Overlap queries check the 3×3×3 neighborhood of the candidate cell, ensuring all
/// potential overlaps are found without a full O(N²) scan.
/// Periodic boundary info for minimum-image overlap checks during insertion.
pub(super) struct PeriodicBox {
    pub(super) is_periodic: [bool; 3],
    pub(super) box_low: [f64; 3],
    pub(super) box_size: [f64; 3],
}

impl PeriodicBox {
    pub(super) fn from_domain(domain: &Domain) -> Self {
        PeriodicBox {
            is_periodic: domain.periodic_flags(),
            box_low: domain.boundaries_low,
            box_size: domain.size,
        }
    }

    /// Images of `pos` through the periodic faces that lie at most `reach` outside the box.
    fn images(&self, pos: &[f64; 3], reach: f64) -> impl Iterator<Item = [f64; 3]> {
        let mut images = vec![*pos];
        for d in 0..3 {
            for i in 0..images.len() * usize::from(self.is_periodic[d]) {
                let from_low = images[i][d] - self.box_low[d];
                for (near, shift) in [
                    (from_low <= reach, self.box_size[d]),
                    (self.box_size[d] - from_low <= reach, -self.box_size[d]),
                ] {
                    if near {
                        let mut image = images[i];
                        image[d] += shift;
                        images.push(image);
                    }
                }
            }
        }
        images.into_iter().skip(1)
    }

    /// Compute minimum-image squared distance between two positions.
    pub(super) fn min_image_dist_sq(&self, a: &[f64; 3], b: &[f64; 3]) -> f64 {
        let mut dist_sq = 0.0;
        for d in 0..3 {
            let mut delta = a[d] - b[d];
            if self.is_periodic[d] {
                let half = 0.5 * self.box_size[d];
                if delta > half {
                    delta -= self.box_size[d];
                } else if delta < -half {
                    delta += self.box_size[d];
                }
            }
            dist_sq += delta * delta;
        }
        dist_sq
    }
}

pub(super) struct SpatialHash {
    cell_size: f64,
    cells: HashMap<(i64, i64, i64), Vec<usize>>,
}

impl SpatialHash {
    pub(super) fn new(cell_size: f64) -> Self {
        SpatialHash {
            cell_size,
            cells: HashMap::new(),
        }
    }

    pub(super) fn cell_key(&self, pos: &[f64; 3]) -> (i64, i64, i64) {
        (
            (pos[0] / self.cell_size).floor() as i64,
            (pos[1] / self.cell_size).floor() as i64,
            (pos[2] / self.cell_size).floor() as i64,
        )
    }

    pub(super) fn insert(&mut self, idx: usize, pos: &[f64; 3]) {
        let key = self.cell_key(pos);
        self.cells.entry(key).or_default().push(idx);
    }

    /// Particles in the cell of `pos` and the cells around it.
    fn near(&self, pos: &[f64; 3]) -> impl Iterator<Item = usize> + '_ {
        let (x, y, z) = self.cell_key(pos);
        (0..27)
            .filter_map(move |n| {
                let cell = (x + n % 3 - 1, y + n / 3 % 3 - 1, z + n / 9 - 1);
                self.cells.get(&cell)
            })
            .flatten()
            .copied()
    }

    /// Whether a particle at `pos` is too close to one of `positions`.
    ///
    /// `spacing(i)` is the smallest distance to particle `i`, in contact distances. Across a
    /// periodic face of a large box, contact is enough.
    pub(super) fn has_overlap(
        &self,
        pos: &[f64; 3],
        radius: f64,
        positions: &[[f64; 3]],
        radii: &[f64],
        pbc: &PeriodicBox,
        spacing: impl Fn(usize) -> f64,
    ) -> bool {
        let too_close = |idx: usize, spacing: f64| {
            let min_dist = (radius + radii[idx]) * spacing;
            pbc.min_image_dist_sq(pos, &positions[idx]) <= min_dist * min_dist
        };
        // Boxes below about three cells compare all particles through the faces.
        let small_box = (0..3)
            .any(|d| pbc.is_periodic[d] && pbc.box_size[d] < 3.0 * self.cell_size + 2.2 * radius);
        self.near(pos).any(|idx| too_close(idx, spacing(idx)))
            || (small_box && (0..positions.len()).any(|idx| too_close(idx, spacing(idx))))
            || pbc.images(pos, self.cell_size).any(|image| {
                let mut near = self.near(&image);
                near.any(|idx| too_close(idx, spacing(idx).min(1.0)))
            })
    }
}

/// One globally replicated accepted candidate.  Every rank constructs this
/// record before ownership filtering, so RNG consumption and tag assignment are
/// independent of the domain decomposition.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct InsertCandidate {
    pub(super) pos: [f64; 3],
    pub(super) radius: f64,
    pub(super) vel: [f64; 3],
}

impl InsertCandidate {
    pub(super) fn particle(self, prepared: &PreparedInsert, tag: u32) -> DemParticle {
        DemParticle {
            pos: self.pos,
            vel: self.vel,
            radius: self.radius,
            cutoff_padding: prepared.cutoff_padding,
            density: prepared.density,
            mat_idx: prepared.mat_idx,
            tag,
        }
    }
}

/// Shared deterministic candidate stream for both random insertion schedules.
/// A call consumes the same random draws on every rank and returns `None` for a
/// rejected attempt; callers deliberately keep their distinct tag policies.
pub(super) struct CandidateGenerator {
    rng: StdRng,
    spatial_hash: SpatialHash,
    positions: Vec<[f64; 3]>,
    radii: Vec<f64>,
    pbc: PeriodicBox,
    /// Number of particles from earlier blocks, and the smallest distance to them.
    earlier: usize,
    earlier_spacing: f64,
}

/// Smallest distance between two particles of one block, in contact distances.
pub(super) const BLOCK_SPACING: f64 = 1.1;

/// The same between blocks at the start, which may press a pair together on purpose.
pub(super) const START_SPACING: f64 = 0.999;

impl CandidateGenerator {
    pub(super) fn new(
        prepared: &PreparedInsert,
        domain: &Domain,
        seed: u64,
        capacity: usize,
    ) -> Self {
        Self {
            rng: StdRng::seed_from_u64(seed),
            spatial_hash: SpatialHash::new(Self::cell_size(prepared)),
            positions: Vec::with_capacity(capacity),
            radii: Vec::with_capacity(capacity),
            pbc: PeriodicBox::from_domain(domain),
            earlier: 0,
            earlier_spacing: BLOCK_SPACING,
        }
    }

    fn cell_size(prepared: &PreparedInsert) -> f64 {
        (2.0 * prepared.max_radius * 1.1).max(1e-10)
    }

    /// Starts the random stream of another block, `spacing` away from the accepted particles.
    pub(super) fn restart(&mut self, prepared: &PreparedInsert, seed: u64, spacing: f64) {
        self.rng = StdRng::seed_from_u64(seed);
        self.earlier = self.positions.len();
        self.earlier_spacing = spacing;
        let cell_size = Self::cell_size(prepared);
        if cell_size > self.spatial_hash.cell_size {
            self.spatial_hash = SpatialHash::new(cell_size);
            for (index, pos) in self.positions.iter().enumerate() {
                self.spatial_hash.insert(index, pos);
            }
        }
    }

    pub(super) fn next(&mut self, prepared: &PreparedInsert) -> Option<InsertCandidate> {
        let pos = try_sample_insertion_point(&prepared.region, &mut self.rng)?;
        let radius = prepared
            .radius
            .try_sample(&mut self.rng)
            .expect("PreparedInsert only contains a validated radius specification");
        let spacing = |idx: usize| {
            if idx < self.earlier {
                self.earlier_spacing
            } else {
                BLOCK_SPACING
            }
        };
        if self.spatial_hash.has_overlap(
            &pos,
            radius,
            &self.positions,
            &self.radii,
            &self.pbc,
            spacing,
        ) {
            return None;
        }
        let mut vel = prepared.velocity_base;
        if let Some(normal) = &prepared.velocity_normal {
            vel[0] += normal.sample(&mut self.rng);
            vel[1] += normal.sample(&mut self.rng);
            vel[2] += normal.sample(&mut self.rng);
        }
        let index = self.positions.len();
        self.spatial_hash.insert(index, &pos);
        self.positions.push(pos);
        self.radii.push(radius);
        Some(InsertCandidate { pos, radius, vel })
    }
}
