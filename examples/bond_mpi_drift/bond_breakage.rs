//! Bonds that end must end on every rank in the same step, so breakage does not depend on ranks.
//!
//! Every case runs in its own process, because MPI allows calls from one thread only.

use dirt_core::dirt_atom::DemAtom;
use dirt_core::dirt_bond::BondRemovals;
use dirt_core::dirt_granular::tangential::ContactHistoryStore;
use dirt_core::prelude::*;
use soil_core::BondStore;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::PathBuf;
use std::process::Command;

const CASE: &str = "BOND_BREAKAGE_CONFIG";
const OUTPUT: &str = "BOND_BREAKAGE_OUTPUT";
const REMOVE: &str = "BOND_BREAKAGE_REMOVE";
/// Bead spacing; beads of radius 1 mm overlap, so a pair repels as soon as its bond is gone.
const SPACING: f64 = 0.00195;

const SERIAL: [usize; 3] = [1, 1, 1];
#[cfg(feature = "mpi_backend")]
const LAYOUTS: &[[usize; 3]] = &[[2, 1, 1], [4, 1, 1], [2, 2, 1]];
#[cfg(not(feature = "mpi_backend"))]
const LAYOUTS: &[[usize; 3]] = &[];

#[derive(Clone, Copy)]
struct Bead {
    pos: [f64; 3],
    vel: [f64; 3],
    spin: [f64; 3],
}

/// Repeatable value in `[-1, 1)`.
fn noise(n: usize) -> f64 {
    let x = (n as f64 * 12.9898).sin() * 43758.5453;
    2.0 * (x - x.floor()) - 1.0
}

/// A block of touching beads with one corner at `low`.
fn block(
    count: [usize; 3],
    low: [f64; 3],
    motion: impl Fn(usize, [usize; 3]) -> Bead,
) -> Vec<Bead> {
    let [nx, ny, nz] = count;
    (0..nx * ny * nz)
        .map(|n| {
            let index = [n % nx, n / nx % ny, n / (nx * ny)];
            let mut bead = motion(n, index);
            bead.pos = std::array::from_fn(|d| low[d] + (index[d] as f64 + 0.5) * SPACING);
            bead
        })
        .collect()
}

struct Case {
    dir: PathBuf,
    beads: Vec<Bead>,
    /// Box size; x is periodic.
    size: [f64; 3],
    /// Boundary type of y and z.
    boundary: &'static str,
    modulus: f64,
    breakage: &'static str,
    /// Extra lines of `[neighbor]`.
    neighbor: &'static str,
    /// Whether the run removes bonds by hand.
    remove: bool,
    steps: usize,
}

/// Totals over all ranks after one step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Totals {
    /// Bonds stored with either of their beads; an intact bond counts twice.
    bond_ends: f64,
    contacts: f64,
    /// Sum of the force magnitudes (N).
    force: f64,
    /// Translational and rotational energy (J).
    energy: f64,
}

#[derive(Debug, Default)]
struct Run {
    steps: BTreeMap<usize, Totals>,
    motion: BTreeMap<u32, [f64; 6]>,
    /// Bonds that ended in the step in which one of their beads changed rank.
    ended_while_migrating: usize,
    /// Largest `bonds_broken` thermo value.
    reported_broken: f64,
}

impl Case {
    fn new(name: &str, beads: Vec<Bead>, size: [f64; 3], breakage: &'static str) -> Self {
        let dir = std::env::temp_dir().join(format!("bond_breakage_{name}_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Case {
            dir,
            beads,
            size,
            boundary: "periodic",
            modulus: 1.0e7,
            breakage,
            neighbor: "",
            remove: false,
            steps: 1500,
        }
    }

    /// A drifting periodic bar of 8 x 2 x 2 beads that breaks in one deformation channel.
    fn bar(name: &str, breakage: &'static str, motion: impl Fn(usize, [usize; 3]) -> Bead) -> Self {
        let size = [8.0 * SPACING, 0.008, 0.008];
        let beads = block([8, 2, 2], [0.0, 0.004 - SPACING, 0.004 - SPACING], motion);
        Case::new(name, beads, size, breakage)
    }

    /// Runs `steps` steps, writing or reading a checkpoint as `restart` says.
    fn run(&self, grid: [usize; 3], steps: usize, restart: &str) -> Run {
        let rows: Vec<String> = self
            .beads
            .iter()
            .map(|b| {
                let values = b.pos.iter().chain(&b.vel).chain(&b.spin);
                values.map(f64::to_string).collect::<Vec<_>>().join(",")
            })
            .collect();
        std::fs::write(self.dir.join("beads.csv"), rows.join("\n") + "\n").unwrap();
        let [px, py, pz] = grid;
        let [lx, ly, lz] = self.size;
        let config = format!(
            r#"
[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_high = {lx}
y_high = {ly}
z_high = {lz}
boundary_x = "periodic"
boundary_y = "{boundary}"
boundary_z = "{boundary}"

[neighbor]
skin_fraction = 1.2
bin_size = 0.002
{neighbor}

[[dem.materials]]
name = "glass"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.5
friction = 0.3

[[particles.insert]]
source = "file"
file = "{dir}/beads.csv"
format = "csv"
material = "glass"
radius = 0.001
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, vx = 3, vy = 4, vz = 5 }}

[bonds]
auto_bond = true
youngs_modulus = {modulus:e}
shear_modulus = {modulus:e}
{breakage}

[restart]
{restart}

[[run]]
dt = 1.0e-6
steps = {steps}
"#,
            boundary = self.boundary,
            dir = self.dir.display(),
            modulus = self.modulus,
            breakage = self.breakage,
            neighbor = self.neighbor,
        );
        let exe = std::env::current_exe().expect("test executable path");
        let ranks: usize = grid.iter().product();
        let mut command = if ranks == 1 {
            Command::new(exe)
        } else {
            let mut mpi = Command::new("mpirun");
            mpi.args(["--oversubscribe", "-n", &ranks.to_string()])
                .arg(exe);
            mpi
        };
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, config)
            .env(OUTPUT, &self.dir);
        if self.remove {
            command.env(REMOVE, "1");
        }
        let output = command.output().expect("start the child simulation");
        assert!(
            output.status.success(),
            "{}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
        let mut run = Run::default();
        for rank in 0..ranks {
            let text = std::fs::read_to_string(self.dir.join(format!("state_{rank}"))).unwrap();
            for line in text.lines() {
                let (kind, row) = line.split_once(' ').unwrap();
                let row: Vec<f64> = row.split(' ').map(|x| x.parse().unwrap()).collect();
                match kind {
                    "step" => {
                        let total = run.steps.entry(row[0] as usize).or_default();
                        total.bond_ends += row[1];
                        total.contacts += row[2];
                        total.force += row[3];
                        total.energy += row[4];
                    }
                    "bead" => {
                        let motion = row[1..].try_into().unwrap();
                        let previous = run.motion.insert(row[0] as u32, motion);
                        assert!(previous.is_none(), "bead {} is on two ranks", row[0]);
                    }
                    _ => {
                        run.ended_while_migrating += row[0] as usize;
                        run.reported_broken = run.reported_broken.max(row[1]);
                    }
                }
            }
        }
        run
    }

    /// Compares every rank layout with serial and returns the serial run.
    fn assert_the_rank_layout_does_not_matter(&self, name: &str) -> (Run, usize) {
        let expected = self.run(SERIAL, self.steps, "");
        let mut migrating = 0;
        for &grid in LAYOUTS {
            let run = self.run(grid, self.steps, "");
            assert_same(&run, &expected, &format!("{name} on {grid:?}"));
            assert_eq!(run.reported_broken, expected.reported_broken, "{name}");
            migrating += run.ended_while_migrating;
        }
        (expected, migrating)
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// Requires equal bonds and contacts in every step; force, energy and motion agree to rounding.
fn assert_same(run: &Run, expected: &Run, what: &str) {
    let scale = |part: fn(&Totals) -> f64| expected.steps.values().map(part).fold(0.0, f64::max);
    let (force, energy) = (scale(|t| t.force), scale(|t| t.energy));
    let tolerance = f64::max(1.0e-7, 1.0e5 * Real::EPSILON as f64);
    let mut worst = [0.0_f64; 3];
    let mut shifted = 0;
    for (step, a) in &run.steps {
        let b = &expected.steps[step];
        assert_eq!(a.bond_ends, b.bond_ends, "{what}: bond ends in step {step}");
        if a.contacts != b.contacts {
            // Rounded positions can start a contact one step earlier.
            let difference = (a.contacts - b.contacts).abs();
            let allowed = if Real::EPSILON as f64 > 1.0e-10 {
                1.0
            } else {
                0.0
            };
            assert!(difference <= allowed, "{what}: contacts in step {step}");
            shifted += 1;
        }
        worst[0] = worst[0].max((a.force - b.force).abs() / force);
        worst[1] = worst[1].max((a.energy - b.energy).abs() / energy);
    }
    assert!(100 * shifted < run.steps.len(), "{what}: {shifted} steps");
    let tags = |run: &Run| run.motion.keys().copied().collect::<BTreeSet<_>>();
    assert_eq!(tags(run), tags(expected), "{what}");
    for (tag, a) in &run.motion {
        let b = &expected.motion[tag];
        let error = (3..6).map(|d| (a[d] - b[d]).abs()).fold(0.0, f64::max);
        worst[2] = worst[2].max(error);
    }
    println!("{what}: force, energy, velocity off by {worst:?}");
    assert!(worst.iter().all(|&x| x < tolerance), "{what}: {worst:?}");
}

/// Beads that arrived on this rank in the current step, with their bonds.
#[derive(Default)]
struct Arrivals {
    known: Option<HashSet<u32>>,
    bonds: Vec<(u32, u32)>,
    ended: usize,
}

fn note_arrivals(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<BondStore>>,
    mut arrivals: ResMut<Arrivals>,
) {
    let local: HashSet<u32> = atoms.tag[..atoms.nlocal() as usize]
        .iter()
        .copied()
        .collect();
    arrivals.bonds.clear();
    if let Some(known) = arrivals.known.take() {
        particles.with(|store| {
            for (i, tag) in atoms.tag[..local.len()].iter().enumerate() {
                if !known.contains(tag) {
                    let bonds = store.bonds[i].iter().map(|b| (*tag, b.partner_tag));
                    arrivals.bonds.extend(bonds);
                }
            }
        });
    }
    arrivals.known = Some(local);
}

fn record(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, (Read<DemAtom>, Read<BondStore>, Read<ContactHistoryStore>)>,
    comm: Res<CommResource>,
    run: Res<RunConfig>,
    thermo: Res<Thermo>,
    mut arrivals: ResMut<Arrivals>,
    mut rows: Local<String>,
    mut step: Local<u32>,
) {
    *step += 1;
    let nlocal = atoms.nlocal() as usize;
    let arrivals = &mut *arrivals;
    particles.with(|(dem, store, contacts)| {
        let mut total = [0.0; 4];
        for i in 0..nlocal {
            let square = |v: [f64; 3]| v.iter().map(|x| x * x).sum::<f64>();
            let mass = atoms.mass[i] as f64;
            total[0] += store.bonds[i].len() as f64;
            total[1] += contacts.contacts[i].len() as f64;
            total[2] += square(atoms.force[i].map(|x| x as f64)).sqrt();
            total[3] += 0.5 * mass * square(atoms.vel[i].map(|x| x as f64));
            total[3] += 0.2 * mass * dem.radius[i].powi(2) * square(dem.omega[i]);
            let arrived = arrivals
                .bonds
                .iter()
                .filter(|(tag, _)| *tag == atoms.tag[i]);
            arrivals.ended += arrived.filter(|(_, b)| !store.has_bond(i, *b)).count();
        }
        let now = *step;
        let [bonds, touching, force, energy] = total;
        *rows += &format!("step {now} {bonds} {touching} {force:e} {energy:e}\n");
    });
    if *step == run.current_stage(0).steps {
        for i in 0..nlocal {
            let [x, y, z] = atoms.pos[i];
            let [vx, vy, vz] = atoms.vel[i];
            *rows += &format!(
                "bead {} {x:e} {y:e} {z:e} {vx:e} {vy:e} {vz:e}\n",
                atoms.tag[i]
            );
        }
        let broken = thermo.values.get("bonds_broken").copied().unwrap_or(0.0);
        *rows += &format!("end {} {broken}\n", arrivals.ended);
        let dir = std::env::var(OUTPUT).unwrap();
        std::fs::write(format!("{dir}/state_{}", comm.rank()), &*rows).unwrap();
    }
}

/// Removes the bonds of each bead that crosses a possible rank boundary, on the rank it enters.
///
/// The last rank also removes a bond whose beads it may not hold.
fn remove_bonds(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Read<BondStore>>,
    domain: Res<Domain>,
    comm: Res<CommResource>,
    mut removals: ResMut<BondRemovals>,
    mut step: Local<u32>,
) {
    *step += 1;
    if *step == 100 && comm.rank() + 1 == comm.size() {
        removals.remove(9, 8);
    }
    let quarter = |x: f64| (4.0 * x / domain.size[0]).floor().rem_euclid(4.0);
    particles.with(|store| {
        for i in 0..atoms.nlocal() as usize {
            let x = atoms.pos[i][0] as f64;
            if quarter(x) != quarter(x - atoms.dt * atoms.vel[i][0] as f64) {
                for bond in &store.bonds[i] {
                    removals.remove(atoms.tag[i], bond.partner_tag);
                }
            }
        }
    });
}

/// Sets the spins that the particle file cannot hold.
fn set_spins(
    atoms: Res<Atom>,
    particles: ParticlesWith<'_, Write<DemAtom>>,
    restart: Res<RestartConfig>,
) {
    if restart.read {
        return;
    }
    let dir = std::env::var(OUTPUT).unwrap();
    let text = std::fs::read_to_string(format!("{dir}/beads.csv")).unwrap();
    let rows: Vec<Vec<f64>> = text
        .lines()
        .map(|line| line.split(',').map(|x| x.parse().unwrap()).collect())
        .collect();
    particles.with(|mut dem| {
        for i in 0..atoms.nlocal() as usize {
            dem.omega[i].copy_from_slice(&rows[atoms.tag[i] as usize][6..]);
        }
    });
}

#[test]
#[ignore = "started as a child process by the other tests"]
fn child() {
    let Ok(config) = std::env::var(CASE) else {
        return;
    };
    let mut app = App::new();
    app.add_resource(Config::from_str(&config));
    app.add_resource(Input {
        filename: String::new(),
        output_dir: std::env::var(OUTPUT).ok(),
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(DemBondPlugin);
    app.add_resource(Arrivals::default());
    app.add_setup_system(set_spins, ScheduleSetupSet::PostSetup);
    app.add_update_system(note_arrivals, ParticleSimScheduleSet::PreForce);
    if std::env::var_os(REMOVE).is_some() {
        app.add_update_system(remove_bonds, ParticleSimScheduleSet::PreForce);
    }
    app.add_update_system(record, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();
}

const DRIFT: f64 = 1.0;

/// `1.0` or `-1.0`, alternating between touching beads.
fn alternating([i, j, k]: [usize; 3]) -> f64 {
    [1.0, -1.0][(i + j + k) % 2]
}

fn stretched(n: usize, index: [usize; 3]) -> Bead {
    let pull = 1.5 * alternating([index[0] / 2, 0, 0]);
    Bead {
        pos: [0.0; 3],
        vel: [
            DRIFT + pull + 0.2 * noise(n),
            0.2 * noise(n + 99),
            0.2 * noise(n + 199),
        ],
        spin: [0.0; 3],
    }
}

fn sheared(n: usize, index: [usize; 3]) -> Bead {
    let slide = 2.5 * alternating([index[0], 0, 0]) * (1.0 + 0.4 * noise(n + 99));
    Bead {
        pos: [0.0; 3],
        vel: [DRIFT + 0.2 * noise(n), slide, 0.2 * noise(n + 199)],
        spin: [0.0; 3],
    }
}

/// Opposite spins about `axis`, which bend the bonds across it and twist those along it.
fn spinning(axis: usize) -> impl Fn(usize, [usize; 3]) -> Bead {
    move |n, index| {
        let mut spin = [0.0; 3];
        spin[axis] = 2000.0 * alternating(index) * (1.0 + 0.3 * noise(n));
        Bead {
            pos: [0.0; 3],
            vel: [DRIFT + 0.2 * noise(n), 0.2 * noise(n + 99), 0.0],
            spin,
        }
    }
}

const STRETCH: &str =
    r#"breakage = { kind = "axial_strain", tensile = { kind = "constant", value = 0.01 } }"#;
const SHEAR: &str = r#"breakage = { kind = "interaction_linear_strain", shear = { kind = "constant", value = 0.02 } }"#;
const BENDING: &str = r#"breakage = { kind = "interaction_linear_strain", bending = { kind = "constant", value = 0.02 } }"#;
const TORSION: &str = r#"breakage = { kind = "interaction_linear_strain", twist = { kind = "constant", value = 0.02 } }"#;
const WEIBULL: &str = r#"breakage = { kind = "combined_strain", tensile = { kind = "weibull", mean = 0.02, m = 4.0, l_calib = 0.002 }, shear = { kind = "constant", value = 0.05 } }"#;

/// Bond ends in the first and last step, and in how many steps bonds ended.
fn bond_history(run: &Run) -> (f64, f64, usize) {
    let ends: Vec<f64> = run.steps.values().map(|t| t.bond_ends).collect();
    let changes = ends.windows(2).filter(|w| w[0] != w[1]).count();
    (ends[0], ends[ends.len() - 1], changes)
}

fn assert_breaks_alike(case: &Case, name: &str) -> usize {
    let (serial, migrating) = case.assert_the_rank_layout_does_not_matter(name);
    let (first, last, steps) = bond_history(&serial);
    println!("{name}: {first} to {last} bond ends in {steps} steps, {migrating} migrating");
    assert!(
        last < 0.8 * first && steps > 2,
        "{name}: too few bonds break"
    );
    let contacts = |t: &Totals| t.contacts;
    assert!(serial.steps.values().map(contacts).fold(0.0, f64::max) > 4.0);
    migrating
}

#[test]
fn bonds_broken_by_stretch_shear_bending_or_torsion_end_on_every_rank() {
    let bar = Case::bar("stretch", STRETCH, stretched);
    assert_breaks_alike(&bar, "stretch");
    let bar = Case::bar("shear", SHEAR, sheared);
    assert_breaks_alike(&bar, "shear");
    let bar = Case::bar("bending", BENDING, spinning(2));
    assert_breaks_alike(&bar, "bending");
    let bar = Case::bar("torsion", TORSION, spinning(0));
    assert_breaks_alike(&bar, "torsion");
}

/// A cube of beads that flies apart; its fragments meet again across the periodic faces.
fn cluster(name: &str) -> Case {
    let side = 5.0 * SPACING;
    let size = [side + 0.004; 3];
    let beads = block([5, 5, 5], [0.002; 3], |n, _| Bead {
        pos: [0.0; 3],
        vel: std::array::from_fn(|d| [DRIFT, 0.0, 0.0][d] + 2.5 * noise(3 * n + d)),
        spin: std::array::from_fn(|d| 800.0 * noise(3 * n + d + 1000)),
    });
    Case::new(name, beads, size, WEIBULL)
}

#[test]
fn a_cluster_fragments_alike_on_every_rank_layout() {
    let mut case = cluster("cluster");
    case.steps = 3000;
    assert_breaks_alike(&case, "cluster");
}

/// Triples `a - b - c` in which `b` leaves through the upper y face and `a` and `c` then meet.
fn triples() -> Case {
    let size = [0.024, 0.006, 0.006];
    let mut beads = Vec::new();
    for x in [0.0061, 0.0121, 0.0181, 0.0239] {
        let bead = |dx: f64, y: f64, vx: f64| Bead {
            pos: [(x + dx) % size[0], y, 0.003],
            vel: [vx, 1.0, 0.0],
            spin: [0.0; 3],
        };
        beads.extend([
            bead(-0.0014, 0.0043, 1.0),
            bead(0.0, 0.0043 + 0.00135, 0.0),
            bead(0.0014, 0.0043, -1.0),
        ]);
    }
    let mut case = Case::new("leaving", beads, size, "");
    case.boundary = "fixed";
    case.modulus = 1.0e4;
    case
}

#[test]
fn bonds_of_a_bead_that_leaves_the_box_end_on_every_rank() {
    let (serial, _) = triples().assert_the_rank_layout_does_not_matter("leaving");
    let (first, last, _) = bond_history(&serial);
    assert_eq!((first, last), (16.0, 0.0), "the partners keep no bond");
    let contacts = serial.steps.values().map(|t| t.contacts);
    assert!(
        contacts.fold(0.0, f64::max) > 0.0,
        "the outer beads must meet"
    );
    assert_eq!(serial.reported_broken, 0.0, "no bond failed");
}

#[test]
fn broken_bonds_stay_broken_on_every_rank_after_a_restart() {
    let case = cluster("restart");
    let half = 1000;
    for grid in std::iter::once(&SERIAL).chain(LAYOUTS) {
        let mut expected = case.run(*grid, 2 * half, "");
        let first = case.run(*grid, half, &format!("interval = {}", half - 1));
        let resumed = case.run(*grid, half, "read = true");
        let (before, after, _) = bond_history(&first);
        assert!(
            after < 0.9 * before,
            "bonds must break before the checkpoint"
        );
        let second_half = expected.steps.split_off(&(half + 1)).into_iter();
        expected.steps = second_half.map(|(k, total)| (k - half, total)).collect();
        assert_eq!(expected.steps.len(), half);
        assert_same(&resumed, &expected, &format!("restart on {grid:?}"));
    }
}

#[test]
fn bonds_removed_by_hand_end_on_every_rank() {
    let mut bar = Case::bar("by_hand", "", stretched);
    bar.neighbor = "every = 1\ncheck = false";
    bar.remove = true;
    let migrating = assert_breaks_alike(&bar, "by hand");
    assert!(LAYOUTS.is_empty() || migrating > 0, "beads must migrate");
}

#[test]
fn bonds_that_break_while_a_bead_changes_rank_end_on_every_rank() {
    let mut case = cluster("migrating");
    for bead in &mut case.beads {
        bead.vel[0] += 20.0;
    }
    case.neighbor = "every = 1\ncheck = false";
    let migrating = assert_breaks_alike(&case, "migrating");
    assert!(LAYOUTS.is_empty() || migrating > 0, "beads must migrate");
}
