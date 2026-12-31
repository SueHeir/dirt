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

/// Periodic boundary info for minimum-image overlap checks during insertion.
pub struct PeriodicBox {
    pub(super) is_periodic: [bool; 3],
    pub(super) box_low: [f64; 3],
    pub(super) box_size: [f64; 3],
    /// Shift of the upper y and z faces of a sheared box: `[xy, xz, yz]`.
    pub(super) tilt: [f64; 3],
}

impl PeriodicBox {
    /// The box of `domain` as it is now.
    pub fn from_domain(domain: &Domain) -> Self {
        PeriodicBox {
            is_periodic: domain.periodic_flags(),
            box_low: domain.boundaries_low,
            box_size: domain.size,
            tilt: domain.tilt,
        }
    }

    /// Images of `pos` through the periodic faces that lie at most `reach` outside the box.
    pub fn images(&self, pos: &[f64; 3], reach: f64) -> impl Iterator<Item = [f64; 3]> {
        let [xy, xz, yz] = self.tilt;
        let [lx, ly, lz] = self.box_size;
        let edges = [[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]];
        let shifted =
            |pos: [f64; 3], edge: [f64; 3], n: f64| [0, 1, 2].map(|d| pos[d] + n * edge[d]);
        let mut images = vec![*pos];
        for d in (0..3).rev() {
            for i in 0..images.len() * usize::from(self.is_periodic[d]) {
                let mut from_low = images[i][d] - self.box_low[d];
                if i > 0 && self.is_sheared() {
                    // The shift through a higher face may have left the box along this axis.
                    let boxes = (from_low / self.box_size[d]).floor();
                    images[i] = shifted(images[i], edges[d], -boxes);
                    from_low -= boxes * self.box_size[d];
                }
                for (near, n) in [
                    (from_low <= reach, 1.0),
                    (self.box_size[d] - from_low <= reach, -1.0),
                ] {
                    if near {
                        images.push(shifted(images[i], edges[d], n));
                    }
                }
            }
        }
        images.into_iter().skip(1)
    }

    /// `pos` moved into the box through the periodic faces of a box that is not sheared.
    pub fn wrap(&self, pos: &[f64; 3]) -> [f64; 3] {
        std::array::from_fn(|d| {
            let boxes = ((pos[d] - self.box_low[d]) / self.box_size[d]).floor();
            pos[d] - boxes * self.box_size[d] * f64::from(u8::from(self.is_periodic[d]))
        })
    }

    fn is_sheared(&self) -> bool {
        self.tilt != [0.0; 3]
    }

    /// Compute minimum-image squared distance between two positions in a box that is not sheared.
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

/// Grid-based spatial hash for fast overlap detection during particle insertion.
///
/// Divides space into cubic cells of size `cell_size`. Overlap queries check the 3×3×3
/// neighborhood of the candidate cell, which holds everything within one cell size of the
/// candidate, without a full O(N²) scan.
pub struct SpatialHash {
    cell_size: f64,
    /// The indices in `cells`, in the order of insertion.
    members: Vec<usize>,
    cells: HashMap<(i64, i64, i64), Vec<usize>>,
}

impl SpatialHash {
    /// An empty grid with cubic cells of `cell_size`.
    pub fn new(cell_size: f64) -> Self {
        SpatialHash {
            cell_size,
            members: Vec::new(),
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

    /// Adds the particle with index `idx` at `pos`.
    pub fn insert(&mut self, idx: usize, pos: &[f64; 3]) {
        let key = self.cell_key(pos);
        self.cells.entry(key).or_default().push(idx);
        self.members.push(idx);
    }

    /// Particles in the cell of `pos` and the cells around it.
    pub fn near(&self, pos: &[f64; 3]) -> impl Iterator<Item = usize> + '_ {
        let (x, y, z) = self.cell_key(pos);
        (0..27)
            .filter_map(move |n| {
                // The cell of `pos` first, which most often holds what is in the way.
                let n = (n + 13) % 27;
                let cell = (x + n % 3 - 1, y + n / 3 % 3 - 1, z + n / 9 - 1);
                self.cells.get(&cell)
            })
            .flatten()
            .copied()
    }

    /// Finds a particle that is too close to one of `radius` at `pos`.
    ///
    /// `spacing(i)` is the smallest distance to particle `i`, in contact distances, or `None` to
    /// skip it. Across a periodic face of a large box, contact is enough.
    pub(super) fn find_overlap(
        &self,
        pos: &[f64; 3],
        radius: f64,
        positions: &[[f64; 3]],
        radii: &[f64],
        pbc: &PeriodicBox,
        spacing: impl Fn(usize) -> Option<f64>,
    ) -> Option<usize> {
        let too_close = |at: &[f64; 3], idx: usize, limit: f64| {
            spacing(idx).is_some_and(|spacing| {
                let min_dist = (radius + radii[idx]) * spacing.min(limit);
                let distance_sq = if pbc.is_sheared() {
                    (0..3).map(|d| (at[d] - positions[idx][d]).powi(2)).sum()
                } else {
                    pbc.min_image_dist_sq(pos, &positions[idx])
                };
                distance_sq <= min_dist * min_dist
            })
        };
        // Boxes below about three cells compare all particles through the faces.
        let small_box = !pbc.is_sheared()
            && (0..3).any(|d| {
                pbc.is_periodic[d] && pbc.box_size[d] < 3.0 * self.cell_size + 2.2 * radius
            });
        let all = if small_box { &self.members[..] } else { &[] };
        let mut inside = self.near(pos).chain(all.iter().copied());
        inside
            .find(|&idx| too_close(pos, idx, f64::INFINITY))
            .or_else(|| {
                pbc.images(pos, self.cell_size)
                    .find_map(|image| self.near(&image).find(|&idx| too_close(&image, idx, 1.0)))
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
    /// The particles of all blocks with one largest radius, for each such radius.
    lists: Vec<(f64, SpatialHash)>,
    positions: Vec<[f64; 3]>,
    radii: Vec<f64>,
    pbc: PeriodicBox,
    /// Number of particles from earlier blocks, and the smallest distance to them.
    earlier: usize,
    earlier_spacing: f64,
    /// Index of the first particle of each block.
    starts: Vec<usize>,
    /// Attempts since the last accepted particle.
    failures: u64,
    /// Those of them that only a particle of an earlier block prevented, for each block.
    blocked: Vec<u64>,
}

/// Smallest distance between two particles of one block, in contact distances.
pub(super) const BLOCK_SPACING: f64 = 1.1;

/// The same between blocks at the start, which may press a pair together on purpose.
pub(super) const START_SPACING: f64 = 0.9995;

/// Failed attempts in a row after which a block at the start gives up if another one is in the way.
const MAX_FAILURES: u64 = 100_000;

impl CandidateGenerator {
    pub(super) fn new(
        prepared: &PreparedInsert,
        domain: &Domain,
        seed: u64,
        capacity: usize,
    ) -> Self {
        Self {
            rng: StdRng::seed_from_u64(seed),
            lists: vec![(
                prepared.max_radius,
                SpatialHash::new(Self::cell_size(prepared.max_radius)),
            )],
            positions: Vec::with_capacity(capacity),
            radii: Vec::with_capacity(capacity),
            pbc: PeriodicBox::from_domain(domain),
            earlier: 0,
            earlier_spacing: BLOCK_SPACING,
            starts: vec![0],
            failures: 0,
            blocked: vec![0],
        }
    }

    fn cell_size(max_radius: f64) -> f64 {
        (2.0 * max_radius * 1.1).max(1e-10)
    }

    /// Starts the random stream of another block, `spacing` away from the accepted particles.
    pub(super) fn restart(&mut self, prepared: &PreparedInsert, seed: u64, spacing: f64) {
        self.rng = StdRng::seed_from_u64(seed);
        self.earlier = self.positions.len();
        self.earlier_spacing = spacing;
        self.starts.push(self.earlier);
        self.failures = 0;
        self.blocked = vec![0; self.starts.len()];
        let radius = prepared.max_radius;
        if self.lists.iter().all(|(other, _)| *other != radius) {
            let hash = SpatialHash::new(Self::cell_size(radius));
            self.lists.push((radius, hash));
        }
        // Cells must hold the larger partner of a pair, but larger cells only cost time.
        for (other, hash) in &mut self.lists {
            let cell_size = Self::cell_size(other.max(radius));
            if hash.cell_size != cell_size {
                let members = std::mem::take(&mut hash.members);
                *hash = SpatialHash::new(cell_size);
                for index in members {
                    hash.insert(index, &self.positions[index]);
                }
            }
        }
    }

    /// Finds a particle of this block, or of an `earlier` one, that is too close.
    fn find_overlap(&self, pos: &[f64; 3], radius: f64, earlier: bool) -> Option<usize> {
        let limit = if earlier {
            self.earlier_spacing
        } else {
            BLOCK_SPACING
        };
        let spacing = |idx: usize| ((idx < self.earlier) == earlier).then_some(limit);
        self.lists.iter().find_map(|(_, hash)| {
            hash.find_overlap(
                pos,
                radius,
                &self.positions,
                &self.radii,
                &self.pbc,
                spacing,
            )
        })
    }

    /// The earlier block that most often took a free place since the last accepted particle.
    pub(super) fn blocker(&self) -> Option<usize> {
        let blocks = (0..self.blocked.len()).filter(|&block| self.blocked[block] > 0);
        blocks.max_by_key(|&block| self.blocked[block])
    }

    /// Whether the last [`MAX_FAILURES`] attempts failed and an earlier block is in the way.
    pub(super) fn is_stuck(&self) -> bool {
        self.failures >= MAX_FAILURES && self.blocker().is_some()
    }

    pub(super) fn next(&mut self, prepared: &PreparedInsert) -> Option<InsertCandidate> {
        self.failures += 1;
        let pos = try_sample_insertion_point(&prepared.region, &mut self.rng)?;
        let radius = prepared
            .radius
            .try_sample(&mut self.rng)
            .expect("PreparedInsert only contains a validated radius specification");
        if self.find_overlap(&pos, radius, false).is_some() {
            return None;
        }
        if self.earlier > 0 {
            if let Some(index) = self.find_overlap(&pos, radius, true) {
                let block = self.starts.partition_point(|&start| start <= index) - 1;
                self.blocked[block] += 1;
                return None;
            }
        }
        let mut vel = prepared.velocity_base;
        if let Some(normal) = &prepared.velocity_normal {
            vel[0] += normal.sample(&mut self.rng);
            vel[1] += normal.sample(&mut self.rng);
            vel[2] += normal.sample(&mut self.rng);
        }
        let index = self.positions.len();
        let mut lists = self.lists.iter_mut();
        let own = lists.find(|(radius, _)| *radius == prepared.max_radius);
        let (_, hash) = own.expect("each block has a list");
        hash.insert(index, &pos);
        self.failures = 0;
        self.blocked.fill(0);
        self.positions.push(pos);
        self.radii.push(radius);
        Some(InsertCandidate { pos, radius, vel })
    }
}
