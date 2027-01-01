//! Static groups, contact history and bond history must survive sorting, migration and a restart.
//!
//! Run on 1, 2 or 4 ranks:
//! ```bash
//! cargo build --release --example mpi_state_validation
//! mpiexec -n 4 target/release/examples/mpi_state_validation
//! ```

use std::{
    any::TypeId,
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
    process::ExitCode,
};

use dirt_atom::DemAtom;
use dirt_core::dirt_bond::BondHistoryStore;
use dirt_core::dirt_granular::tangential::ContactHistoryStore;
use dirt_core::prelude::*;
use dirt_core::soil_core::{
    finalize_mpi, BondStore, CommunicationPlugin, DomainPlugin, GroupPlugin, GroupRegistry,
    NeighborPlugin, RunPlugin,
};
use dirt_test_utils::time_limit::new_dir;

/// Steps up to and including the one that writes the checkpoint.
const BEFORE: usize = 2001;
/// Steps of the runs that only prepare a checkpoint for a changed bond configuration.
const SHORT: usize = 101;
/// Steps compared after the restart.
const AFTER: usize = 2000;
/// Largest accepted difference, relative to the largest value of the same quantity.
const TOLERANCE: f64 = 1.0e-9;

const BOX: f64 = 0.02;
const CHAINS: usize = 4;
const CHAIN_LENGTH: usize = 4;
const BOND_ENTRIES: f64 = (2 * CHAINS * (CHAIN_LENGTH - 1)) as f64;

const BELT: [f64; 3] = [12.0, 7.0, 0.0];
/// A block that atoms leave and enter during the run, and a group fix that acts on it.
const GROUPS: &str = r#"
[[group]]
name = "belt"
region = { type = "block", min = [0.004, 0.0, 0.012], max = [0.013, 0.02, 0.02] }
dynamic = false

[[move_linear]]
group = "belt"
vx = 12.0
vy = 7.0
"#;

fn in_belt(pos: [f64; 3]) -> bool {
    (0.004..=0.013).contains(&pos[0]) && pos[2] >= 0.012
}

/// Bonds the chains, which stretch by less than 2 % before the first short checkpoint.
const AUTO_BOND: &str = "auto_bond = true\nbond_tolerance = 1.02";
/// Bonds the chains and breaks each bond as soon as it stretches.
const BRITTLE_BOND: &str = r#"auto_bond = true
bond_tolerance = 1.02
breakage = { kind = "axial_strain", tensile = { kind = "constant", value = 1.0e-15 } }"#;

#[derive(Clone, Copy)]
struct Setup {
    decomp: [i32; 3],
    sort_every: usize,
    format: &'static str,
    /// Lines at the top of `[bonds]`.
    bonds: &'static str,
    /// Steps between checkpoints of a run that starts fresh.
    interval: usize,
}

/// Leaning chains that start inside one rank and span two at the checkpoint, on every grid used here.
fn write_chains(path: &Path) {
    let mut rows = String::new();
    for chain in 0..CHAINS {
        for bead in 0..CHAIN_LENGTH {
            let (c, b) = (chain as f64, bead as f64);
            let x = 0.0013 + 0.005 * c + 0.0008 * b;
            let z = 0.0015 + 2.72_f64.sqrt() * 0.001 * b;
            let (vx, vy) = (6.25 + 0.2 * (b - 1.5), 3.75 - 0.1 * (b - 1.5));
            rows += &format!("{x:?},{x:?},{z:?},{vx:?},{vy:?}\n");
        }
    }
    fs::write(path, rows).unwrap();
}

/// A LAMMPS data file with the bonds of the first chain only.
fn write_first_chain_bonds(path: &Path) {
    let bonds: String = (1..CHAIN_LENGTH)
        .map(|b| format!("{b} 1 {} {b}\n", b - 1))
        .collect();
    let count = CHAIN_LENGTH - 1;
    fs::write(
        path,
        format!("one chain\n\n{count} bonds\n\nBonds\n\n{bonds}"),
    )
    .unwrap();
}

fn build(setup: Setup, dir: &Path, read: bool, extra: &str) -> App {
    let Setup {
        decomp: [px, py, pz],
        sort_every,
        format,
        bonds,
        interval,
    } = setup;
    let chains = dir.join("chains.csv");
    let interval = if read { 0 } else { interval };
    let mut app = App::new();
    app.add_resource(Config::from_str(&format!(
        r#"
[domain]
x_high = {BOX:?}
y_high = {BOX:?}
z_high = {BOX:?}

[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[neighbor]
skin_fraction = 1.2
bin_size = 0.0008
every = 1
check = false
sort_every = {sort_every}

[dem]
contact_model = "hertz"
rolling_model = "sds"
twisting_model = "sds"

[[dem.materials]]
name = "glass"
youngs_mod = 7.0e7
poisson_ratio = 0.245
restitution = 0.9
friction = 0.3
rolling_friction = 0.1
twisting_friction = 0.1
rolling_stiffness = 1.0e-3
twisting_stiffness = 1.0e-3

[[particles.insert]]
source = "file"
file = "{chains}"
format = "csv"
material = "glass"
radius = 0.001
density = 2500.0
columns = {{ x = 0, y = 1, z = 2, vx = 3, vy = 4 }}

[[particles.insert]]
material = "glass"
count = 200
radius = 0.001
density = 2500.0
velocity = 0.5
velocity_x = 5.0
velocity_y = 4.0
region = {{ type = "block", min = [0.001, 0.001, 0.0105], max = [0.019, 0.019, 0.019] }}
seed = 5

[bonds]
{bonds}
youngs_modulus = 1.0e7
shear_modulus = 4.0e6
beta_normal = 0.01
beta_shear = 0.01
beta_twist = 0.01
beta_bending = 0.01

[restart]
interval = {interval}
format = "{format}"
read = {read}

[run]
steps = 1000000
dt = 1.0e-6

{extra}"#,
        chains = chains.display()
    )));
    app.add_resource(Input {
        filename: "state.toml".to_string(),
        output_dir: Some(dir.to_string_lossy().into_owned()),
    });
    app.add_plugins(CommunicationPlugin)
        .add_plugins(DomainPlugin)
        .add_plugins(NeighborPlugin)
        .add_plugins(GroupPlugin)
        .add_plugins(RunPlugin)
        .add_plugins(PrintPlugin)
        .add_plugins(GranularDefaultPlugins)
        .add_plugins(DemBondPlugin)
        .add_plugins(FixesPlugin);
    app.prepare();
    app
}

fn sum(app: &App, local: f64) -> f64 {
    app.get_resource_ref::<CommResource>()
        .unwrap()
        .all_reduce_sum_f64(local)
}

fn max(app: &App, local: f64) -> f64 {
    -app.get_resource_ref::<CommResource>()
        .unwrap()
        .all_reduce_min_f64(-local)
}

/// Tags of the local atoms, in row order.
fn local_tags(app: &App) -> Vec<u32> {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    atoms.tag[..atoms.nlocal() as usize].to_vec()
}

/// History of one rank, by kind and then by tag, partner tag and position in the row.
type State = BTreeMap<&'static str, BTreeMap<(u32, u32, usize), Vec<f64>>>;

/// Position, velocity and angular velocity of every atom on all ranks, indexed by tag.
fn motion(app: &App) -> Vec<[f64; 9]> {
    let nlocal = local_tags(app).len();
    let mut rows = vec![[0.0; 9]; sum(app, nlocal as f64) as usize];
    {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let dem = registry.expect::<DemAtom>("motion");
        for i in 0..nlocal {
            let row = &mut rows[atoms.tag[i] as usize];
            for d in 0..3 {
                row[d] = atoms.pos[i][d] as f64;
                row[d + 3] = atoms.vel[i][d] as f64;
                row[d + 6] = dem.omega[i][d];
            }
        }
    }
    for value in rows.iter_mut().flatten() {
        *value = sum(app, *value);
    }
    rows
}

/// Compares positions by their nearest periodic image; the runs may wrap an atom at different steps.
fn compare_motion(a: &[[f64; 9]], b: &[[f64; 9]]) -> Result<String, String> {
    if a.len() != b.len() {
        return Err(format!("{} atoms became {}", a.len(), b.len()));
    }
    let mut worst = 0.0_f64;
    for (k, name) in ["position", "velocity", "angular velocity"]
        .iter()
        .enumerate()
    {
        let columns = 3 * k..3 * k + 3;
        let (mut scale, mut largest) = (0.0_f64, 0.0_f64);
        for (x, y) in a.iter().zip(b) {
            for c in columns.clone() {
                let mut difference = x[c] - y[c];
                if k == 0 {
                    difference -= BOX * (difference / BOX).round();
                }
                scale = scale.max(x[c].abs());
                assert!(difference.is_finite(), "{name} is not finite");
                largest = largest.max(difference.abs());
            }
        }
        if largest > TOLERANCE * scale {
            return Err(format!("{name}: differs by {:.1e}", largest / scale));
        }
        worst = worst.max(largest / scale);
    }
    Ok(format!("largest difference {worst:.1e}"))
}

/// Every stored contact, bond and bond history of the local atoms.
fn history(app: &App) -> State {
    let atoms = app.get_resource_ref::<Atom>().unwrap();
    let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
    let contacts = registry.expect::<ContactHistoryStore>("history");
    let bonds = registry.expect::<BondStore>("history");
    let bond_history = registry.expect::<BondHistoryStore>("history");
    let mut state = State::new();
    for i in 0..atoms.nlocal() as usize {
        let tag = atoms.tag[i];
        for (n, (partner, values, _)) in contacts.contacts[i].iter().enumerate() {
            state
                .entry("contact history")
                .or_default()
                .insert((tag, *partner, n), values.to_vec());
        }
        for (n, bond) in bonds.bonds[i].iter().enumerate() {
            state
                .entry("bonds")
                .or_default()
                .insert((tag, bond.partner_tag, n), vec![bond.r0]);
        }
        for (n, h) in bond_history.history[i].iter().enumerate() {
            for (name, values) in [
                ("bond shear", h.delta_t),
                ("bond rotation", h.delta_theta),
                ("bond axis", h.axis),
            ] {
                state
                    .entry(name)
                    .or_default()
                    .insert((tag, h.partner_tag, n), values.to_vec());
            }
        }
    }
    state
}

/// Largest difference over all ranks, relative to the largest value of each quantity.
fn compare(app: &App, name: &str, a: &State, b: &State) -> Result<f64, String> {
    let empty = BTreeMap::new();
    let (a, b) = (a.get(name).unwrap_or(&empty), b.get(name).unwrap_or(&empty));
    let missing = a.keys().filter(|k| !b.contains_key(k)).count();
    let extra = b.keys().filter(|k| !a.contains_key(k)).count();
    let (missing, extra) = (sum(app, missing as f64), sum(app, extra as f64));
    let (mut scale, mut worst) = (0.0_f64, 0.0_f64);
    for (key, values) in a {
        for (x, y) in values.iter().zip(b.get(key).unwrap_or(values)) {
            scale = scale.max(x.abs());
            assert!(y.is_finite(), "{name} is not finite");
            worst = worst.max((x - y).abs());
        }
    }
    let (scale, worst) = (max(app, scale), max(app, worst));
    let total = sum(app, a.len() as f64);
    if missing > 0.0 || extra > 0.0 {
        return Err(format!(
            "{name}: {missing} missing and {extra} extra of {total}"
        ));
    }
    if total == 0.0 || scale == 0.0 {
        return Err(format!("{name}: nothing to compare"));
    }
    if worst > TOLERANCE * scale {
        return Err(format!("{name}: differs by {:.1e}", worst / scale));
    }
    Ok(worst / scale)
}

fn compare_history(app: &App, a: &State, b: &State) -> Result<String, String> {
    let results = [
        "contact history",
        "bonds",
        "bond shear",
        "bond rotation",
        "bond axis",
    ]
    .map(|name| compare(app, name, a, b));
    let mut worst = 0.0_f64;
    for result in results {
        worst = worst.max(result?);
    }
    Ok(format!("largest difference {worst:.1e}"))
}

fn advance(app: &mut App, steps: usize) {
    for _ in 0..steps {
        app.run();
    }
}

/// Fails unless atoms changed rank, and row order too if sorting is on.
fn exercised(app: &App, setup: Setup, before: &[u32]) -> Result<String, String> {
    let after = local_tags(app);
    let (mut old, mut new) = (before.to_vec(), after.clone());
    old.sort_unstable();
    new.sort_unstable();
    let migrated = sum(app, new.iter().filter(|t| !old.contains(t)).count() as f64);
    let reordered = sum(app, f64::from(before != after));
    if setup.decomp != [1, 1, 1] && migrated == 0.0 {
        return Err("no atom changed rank".to_string());
    }
    if setup.sort_every > 0 && reordered == 0.0 {
        return Err("no atom changed row".to_string());
    }
    Ok(format!("{migrated} atoms ended on another rank"))
}

/// Checks the group of every atom, and the velocity its fix prescribes, at every step.
fn check_groups(setup: Setup, dir: &Path) -> Result<String, String> {
    let mut app = build(setup, dir, false, GROUPS);
    let tags = local_tags(&app);
    let mut expected = vec![0.0; sum(&app, tags.len() as f64) as usize];
    {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        for (i, &tag) in tags.iter().enumerate() {
            expected[tag as usize] = f64::from(in_belt(atoms.pos[i].map(|v| v as f64)));
        }
    }
    let expected: Vec<bool> = expected.iter().map(|&v| sum(&app, v) == 1.0).collect();
    let members = expected.iter().filter(|&&m| m).count();
    let mut left = 0.0_f64;
    for step in 0..BEFORE {
        app.run();
        let (mut wrong, mut outside, mut found) = (0, 0, 0);
        {
            let atoms = app.get_resource_ref::<Atom>().unwrap();
            let groups = app.get_resource_ref::<GroupRegistry>().unwrap();
            let mask = &groups.expect("belt").mask;
            for i in 0..atoms.nlocal() as usize {
                let member = expected[atoms.tag[i] as usize];
                let carried = atoms.vel[i].map(|v| v as f64) == BELT;
                wrong += usize::from(mask[i] != member || carried != member);
                found += usize::from(member);
                outside += usize::from(member && !in_belt(atoms.pos[i].map(|v| v as f64)));
            }
        }
        let wrong = sum(&app, wrong as f64);
        let found = sum(&app, found as f64);
        left = left.max(sum(&app, outside as f64));
        // The fix prescribes velocities from the start of the first step.
        if wrong > 0.0 || found != members as f64 {
            return Err(format!("step {step}: {wrong} wrong atoms, {found} members"));
        }
    }
    if members == 0 || left == 0.0 {
        return Err("no member left the region".to_string());
    }
    exercised(&app, setup, &tags).map(|note| format!("{members} members, {note}"))
}

/// Fails unless bonded atoms changed rank and some bonds now join atoms of two ranks.
fn bonds_cross_ranks(app: &App, before: &[u32]) -> Result<String, String> {
    let (mut migrated, mut spanning) = (0, 0);
    {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let store = registry.expect::<BondStore>("bonds");
        let local = &atoms.tag[..atoms.nlocal() as usize];
        for (tag, bonds) in local.iter().zip(&store.bonds) {
            migrated += usize::from(!bonds.is_empty() && !before.contains(tag));
            spanning += bonds
                .iter()
                .filter(|bond| !local.contains(&bond.partner_tag))
                .count();
        }
    }
    let migrated = sum(app, migrated as f64);
    // Each rank that shares a bond counts it once.
    let spanning = sum(app, spanning as f64) / 2.0;
    let note = format!("{migrated} bonded atoms changed rank, {spanning} bonds span ranks");
    if migrated == 0.0 || spanning == 0.0 {
        return Err(note);
    }
    Ok(note)
}

fn check_restart(setup: Setup, dir: &Path, report: &mut dyn FnMut(&str, Result<String, String>)) {
    let mut reference = build(setup, dir, false, "");
    let tags = local_tags(&reference);
    advance(&mut reference, BEFORE);
    let saved = history(&reference);
    let saved_motion = motion(&reference);
    let entries = saved.get("bonds").map_or(0, BTreeMap::len);
    let entries = sum(&reference, entries as f64);
    report(
        "the checkpoint holds every bond",
        if entries == BOND_ENTRIES {
            exercised(&reference, setup, &tags)
        } else {
            Err(format!("{entries} bond entries, expected {BOND_ENTRIES}"))
        },
    );

    if setup.decomp != [1, 1, 1] {
        let outcome = bonds_cross_ranks(&reference, &tags);
        report("the checkpoint holds bonds that span ranks", outcome);
    }

    let mut resumed = build(setup, dir, true, "");
    let outcome = compare_history(&resumed, &saved, &history(&resumed));
    report("contact and bond history are restored", outcome);
    let outcome = compare_motion(&saved_motion, &motion(&resumed));
    report("motion is restored", outcome);

    advance(&mut reference, AFTER);
    advance(&mut resumed, AFTER);
    let outcome = compare_motion(&motion(&reference), &motion(&resumed));
    report("the restarted run follows the uninterrupted one", outcome);
}

/// Restarts with `auto_bond` from a short run bonded as `before`; returns the bond entries
/// between chain beads and between any other atoms, on all ranks.
fn bonds_after_restart(setup: Setup, dir: &Path, before: &'static str) -> [f64; 2] {
    let first = Setup {
        bonds: before,
        interval: SHORT - 1,
        ..setup
    };
    let mut app = build(first, dir, false, "");
    advance(&mut app, SHORT);
    let second = Setup {
        bonds: AUTO_BOND,
        ..first
    };
    let app = build(second, dir, true, "");
    let (mut chains, mut others) = (0, 0);
    {
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let store = registry.expect::<BondStore>("bonds");
        let beads = (CHAINS * CHAIN_LENGTH) as u32;
        for (tag, bonds) in atoms.tag.iter().zip(&store.bonds) {
            for bond in bonds {
                if *tag < beads && bond.partner_tag < beads {
                    chains += 1;
                } else {
                    others += 1;
                }
            }
        }
    }
    [sum(&app, chains as f64), sum(&app, others as f64)]
}

/// Checks which bonds a restart with `auto_bond` creates, for three kinds of checkpoint.
fn check_bond_creation(
    setup: Setup,
    dir: &Path,
    clear: &dyn Fn(),
    report: &mut dyn FnMut(&str, Result<String, String>),
) {
    let chain_file = format!(
        "file = {:?}\nformat = \"lammps_data\"",
        dir.join("chain.data")
    );
    let one_chain: &'static str = chain_file.leak();
    let one = (2 * (CHAIN_LENGTH - 1)) as f64;
    for (case, before, expected, others) in [
        ("a run without bonding", "", BOND_ENTRIES, true),
        ("a run that bonded one chain", one_chain, one, false),
        ("a run whose bonds all broke", BRITTLE_BOND, 0.0, false),
    ] {
        clear();
        let [chains, other] = bonds_after_restart(setup, dir, before);
        let outcome = if chains == expected && (others || other == 0.0) {
            Ok(format!("{chains} bond entries in the chains"))
        } else {
            Err(format!(
                "{chains} bond entries in the chains, expected {expected}; {other} elsewhere"
            ))
        };
        report(&format!("auto_bond after {case}"), outcome);
    }
}

/// This rank, the rank count and a scratch directory shared by all ranks.
fn world() -> (i32, i32, PathBuf) {
    let mut app = App::new();
    app.add_resource(Config::from_str(""));
    app.add_plugins(CommunicationPlugin);
    let cell = app.resource_cell(TypeId::of::<CommResource>()).unwrap();
    let comm = cell.borrow();
    let comm = comm.downcast_ref::<CommResource>().unwrap();
    // Rank 0 creates the folder, so that no other run can use it, and tells the others its name.
    let name = if comm.rank() == 0 {
        new_dir("dirt_mpi_state").to_string_lossy().into_owned()
    } else {
        String::new()
    };
    let length = comm.all_reduce_sum_f64(name.len() as f64) as usize;
    let byte = |i: usize| f64::from(name.as_bytes().get(i).copied().unwrap_or(0));
    let bytes = (0..length).map(|i| comm.all_reduce_sum_f64(byte(i)) as u8);
    let dir = PathBuf::from(String::from_utf8(bytes.collect()).expect("the name of rank 0"));
    (comm.rank(), comm.size(), dir)
}

fn barrier() {
    let mut app = App::new();
    app.add_resource(Config::from_str(""));
    app.add_plugins(CommunicationPlugin);
    app.get_resource_ref::<CommResource>().unwrap().barrier();
}

fn main() -> ExitCode {
    let (rank, size, root) = world();
    let decomps: &[[i32; 3]] = match size {
        1 => &[[1, 1, 1]],
        2 => &[[2, 1, 1], [1, 2, 1]],
        4 => &[[2, 2, 1], [1, 4, 1]],
        size => panic!("mpi_state_validation runs on 1, 2 or 4 ranks, not {size}"),
    };
    let mut failures = 0;
    for &decomp in decomps {
        for (sort_every, format) in [(0, "bincode"), (7, "json")] {
            let setup = Setup {
                decomp,
                sort_every,
                format,
                bonds: "auto_bond = true",
                interval: BEFORE - 1,
            };
            let dir = root.join(format!("{decomp:?}_{sort_every}"));
            if rank == 0 {
                fs::create_dir_all(&dir).unwrap();
                write_chains(&dir.join("chains.csv"));
                write_first_chain_bonds(&dir.join("chain.data"));
            }
            barrier();
            let mut report = |case: &str, outcome: Result<String, String>| {
                let failed = outcome.is_err();
                failures += usize::from(failed);
                if rank == 0 {
                    let (mark, note) = match &outcome {
                        Ok(note) => ("ok  ", note),
                        Err(note) => ("FAIL", note),
                    };
                    println!("RESULT {mark} {decomp:?} sort_every={sort_every}: {case}: {note}");
                }
            };
            report(
                "static group and its fix follow their atoms",
                check_groups(setup, &dir),
            );
            let remove_checkpoints = || {
                barrier();
                if rank == 0 {
                    fs::remove_dir_all(dir.join("restart")).unwrap();
                }
                barrier();
            };
            remove_checkpoints();
            check_restart(setup, &dir, &mut report);
            check_bond_creation(setup, &dir, &remove_checkpoints, &mut report);
        }
    }
    barrier();
    if rank == 0 {
        let _ = fs::remove_dir_all(&root);
        println!("RESULT {failures} failing cases on {size} ranks");
    }
    finalize_mpi();
    if failures == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
