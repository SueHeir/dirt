//! Contact history must follow the contact, whichever particle the neighbor list calls `i`.

use dirt_atom::{
    Adhesion, DemAtom, Elastic, Friction, Material, MaterialTable, Mdr, Rolling, Twisting,
};
use dirt_granular::contact::{
    contact_force_core, hertz_mindlin_contact_force, hooke_contact_force, ForcePass,
};
use dirt_granular::tangential::ContactHistoryStore;
use dirt_test_utils::{make_single_comm, ParticleFixture, ParticleSpec, SimulationFixture};
use grass_scheduler::prelude::*;
use soil_core::{
    bin_neighbor_list, neighbor_setup, sort_atoms_by_bin, Atom, AtomDataRegistry, CommState,
    Domain, Neighbor, NeighborConfig, ParticleSimScheduleSet, ParticleStore, ParticlesWith,
    ScheduleSetupSet, Write,
};

const RADII: [f64; 2] = [0.001, 0.0008];
const NORMAL: [f64; 3] = [0.6, -0.8, 0.0];
const TANGENT: [f64; 3] = [0.8, 0.6, 0.0];
const DT: f64 = 1.0e-6;
const STEPS: usize = 400;
/// Crosses several bins in x and y over `STEPS`.
const DRIFT: [f64; 3] = [25.0, 20.0, 0.0];

fn materials(contact: &str, adhesion: Option<&str>) -> MaterialTable {
    let mut table = MaterialTable::new();
    table.contact_model = contact.into();
    table.rolling_model = "sds".into();
    table.twisting_model = "sds".into();
    let mut material = Material::new(
        "grain",
        Elastic::new(7.0e7, 0.25, 0.9).with_hooke_stiffness(1.0e4, 5.0e3),
    )
    .with_friction(Friction {
        sliding: 0.5,
        rolling: 0.3,
        twisting: 0.3,
    })
    .with_rolling(Rolling::Sds {
        stiffness: 1.0e-4,
        damping: 0.0,
    })
    .with_twisting(Twisting::Sds {
        stiffness: 1.0e-4,
        damping: 0.0,
    });
    if contact == "mdr" {
        material = material.with_mdr(Mdr {
            yield_stress: 1.0e5,
            psi_b: 0.5,
            damping: 0.0,
        });
    }
    if let Some(model) = adhesion {
        table.adhesion_model = model.into();
        material = material.with_adhesion(Adhesion::SurfaceEnergy { energy: 0.5 });
    }
    table.add(material).unwrap();
    table.build_pair_tables();
    table
}

/// Prescribed pair motion: load to `deepest`, then hold at `held` (negative is a gap).
struct Motion {
    drift: [f64; 3],
    deepest: f64,
    held: f64,
    step: usize,
}

fn prescribe(
    mut motion: ResMut<Motion>,
    mut atoms: ResMut<Atom>,
    mut comm_state: ResMut<CurrentState<CommState>>,
    particles: ParticlesWith<'_, Write<DemAtom>>,
) {
    let time = motion.step as f64 * DT;
    let ramp = (motion.step as f64 / (STEPS as f64 / 4.0)).min(2.0);
    let overlap = if ramp <= 1.0 {
        motion.deepest * ramp
    } else {
        motion.deepest + (motion.held - motion.deepest) * (ramp - 1.0)
    };
    let separation = RADII[0] + RADII[1] - overlap;
    particles.with(|mut dem| {
        for i in 0..atoms.nlocal() as usize {
            let first = atoms.tag[i] == 0;
            let (along, slip) = if first {
                (0.0, 0.0)
            } else {
                (separation, 0.002)
            };
            for d in 0..3 {
                atoms.pos[i][d] =
                    (0.004 + NORMAL[d] * along + TANGENT[d] * slip * time + motion.drift[d] * time)
                        as _;
                atoms.vel[i][d] = (TANGENT[d] * slip + motion.drift[d]) as _;
            }
            atoms.pos[i][1] += 0.002;
            atoms.force[i] = [0.0; 3];
            dem.omega[i] = if first { [0.0; 3] } else { [3.0, 1.0, 2.0] };
            dem.torque[i] = [0.0; 3];
        }
    });
    comm_state.0 = CommState::FullRebuild;
    motion.step += 1;
}

fn pair() -> SimulationFixture {
    let mut fixture = ParticleFixture::pair(
        ParticleSpec::new(0, [0.004, 0.006, 0.004], RADII[0]),
        ParticleSpec::new(1, [0.005, 0.005, 0.004], RADII[1]),
    )
    .with_timestep(DT)
    .build();
    let mut history = ContactHistoryStore::new();
    history.contacts.resize_with(2, Vec::new);
    fixture.register_atom_data(history);
    fixture
}

/// Force and torque on both tags each step, plus the owner tag of every history entry.
struct Trace {
    loads: Vec<[[f64; 6]; 2]>,
    owners: Vec<Vec<u32>>,
}

fn drive(table: MaterialTable, newton: bool, motion: Motion) -> Trace {
    let mut fixture = pair();
    let hooke = table.contact_model == "hooke";
    fixture.materials = table;
    fixture.neighbor.newton = newton;
    fixture.neighbor.skin_fraction = 1.1;
    fixture.neighbor.bin_min_size = 0.0022;
    let mut domain = Domain::new();
    domain.boundaries_high = [0.02; 3];
    domain.sub_domain_high = [0.02; 3];
    domain.update_derived();

    let mut app = fixture.into_app();
    app.add_resource(domain);
    app.add_resource(motion);
    app.add_resource(NeighborConfig::default());
    app.add_resource(CurrentState(CommState::FullRebuild));
    app.add_resource(make_single_comm());
    app.add_setup_system(neighbor_setup, ScheduleSetupSet::PostSetup);
    app.add_update_system(prescribe, ParticleSimScheduleSet::InitialIntegration);
    app.add_update_system(sort_atoms_by_bin, ParticleSimScheduleSet::PreNeighbor);
    app.add_update_system(bin_neighbor_list, ParticleSimScheduleSet::Neighbor);
    if hooke {
        app.add_update_system(hooke_contact_force, ParticleSimScheduleSet::Force);
    } else {
        app.add_update_system(hertz_mindlin_contact_force, ParticleSimScheduleSet::Force);
    }
    app.organize_systems();
    app.setup();

    let mut trace = Trace {
        loads: Vec::new(),
        owners: Vec::new(),
    };
    for _ in 0..STEPS {
        app.run();
        let atoms = app.get_resource_ref::<Atom>().unwrap();
        let registry = app.get_resource_ref::<AtomDataRegistry>().unwrap();
        let dem = registry.expect::<DemAtom>("trace");
        let history = registry.expect::<ContactHistoryStore>("trace");
        let mut loads = [[0.0; 6]; 2];
        let mut owners = Vec::new();
        for i in 0..2 {
            let row = &mut loads[atoms.tag[i] as usize];
            row[..3].copy_from_slice(&atoms.force[i]);
            row[3..].copy_from_slice(&dem.torque[i]);
            owners.extend(history.contacts[i].iter().map(|_| atoms.tag[i]));
        }
        trace.loads.push(loads);
        trace.owners.push(owners);
    }
    trace
}

fn assert_same_loads(reference: &Trace, other: &Trace, label: &str) {
    for column in 0..6 {
        let peak = |t: &Trace| {
            t.loads
                .iter()
                .flat_map(|l| [l[0][column].abs(), l[1][column].abs()])
                .fold(0.0, f64::max)
        };
        let scale = peak(reference);
        for step in 0..STEPS {
            for tag in 0..2 {
                let (a, b) = (
                    reference.loads[step][tag][column],
                    other.loads[step][tag][column],
                );
                assert!(
                    (a - b).abs() <= 1.0e-8 * scale,
                    "{label}: step {step} tag {tag} column {column}: {a:e} vs {b:e}"
                );
            }
        }
    }
}

fn assert_drift_invariant(contact: &str, adhesion: Option<&str>, deepest: f64, held: f64) {
    let run = |drift| {
        drive(
            materials(contact, adhesion),
            true,
            Motion {
                drift,
                deepest,
                held,
                step: 0,
            },
        )
    };
    let rest = run([0.0; 3]);
    let drifting = run(DRIFT);
    let flips = drifting
        .owners
        .windows(2)
        .filter(|w| !w[0].is_empty() && !w[1].is_empty() && w[0] != w[1])
        .count();
    assert!(
        flips >= 2,
        "{contact}: the drift must flip the pair, got {flips}"
    );
    assert!(
        drifting.owners.iter().skip(1).all(|o| o.len() == 1),
        "{contact}: a contact must have exactly one history entry"
    );
    let last = rest.loads[STEPS - 1][0];
    assert!(
        last.iter().any(|v| *v != 0.0),
        "{contact}: contact is unloaded"
    );
    assert_same_loads(&rest, &drifting, contact);
}

#[test]
fn hertz_springs_survive_pair_flips() {
    assert_drift_invariant("hertz", None, 1.0e-5, 6.0e-6);
}

#[test]
fn hooke_springs_survive_pair_flips() {
    assert_drift_invariant("hooke", None, 1.0e-5, 6.0e-6);
}

#[test]
fn mdr_plastic_history_survives_pair_flips() {
    assert_drift_invariant("mdr", None, 4.0e-5, 3.9e-5);
}

#[test]
fn jkr_neck_survives_pair_flips_across_a_gap() {
    assert_drift_invariant("hertz", Some("jkr_full"), 5.0e-6, -4.0e-7);
}

#[test]
fn full_list_keeps_one_history_per_side() {
    let run = |newton| {
        drive(
            materials("hertz", None),
            newton,
            Motion {
                drift: DRIFT,
                deepest: 1.0e-5,
                held: 6.0e-6,
                step: 0,
            },
        )
    };
    let half = run(true);
    let full = run(false);
    assert!(full.owners.iter().skip(1).all(|o| o.len() == 2));
    assert_same_loads(&half, &full, "newton off");
}

fn directed_pair(owner: usize) -> Neighbor {
    let mut neighbor = Neighbor::new();
    neighbor.newton = true;
    neighbor.neighbor_offsets = if owner == 0 {
        vec![0, 1, 1]
    } else {
        vec![0, 0, 1]
    };
    neighbor.neighbor_indices = vec![1 - owner as u32];
    neighbor
}

fn step(
    atoms: &mut Atom,
    registry: &AtomDataRegistry,
    table: &MaterialTable,
    neighbor: &Neighbor,
) -> [f64; 3] {
    let n = atoms.len();
    for i in 0..n {
        atoms.force[i] = [0.0; 3];
    }
    registry.zero_all(n);
    contact_force_core(atoms, neighbor, registry, table, None, ForcePass::All);
    let row = atoms.tag.iter().position(|t| *t == 0).unwrap();
    atoms.force[row]
}

#[test]
fn stored_twist_gives_the_same_torque_from_either_side() {
    let table = materials("hertz", None);
    let torque = |owner: usize| {
        let (mut atoms, _, registry, _) = pair().into_parts();
        atoms.pos[1] = [0.004 + 0.00179, 0.006, 0.004];
        let mut history = [0.0; dirt_granular::tangential::CONTACT_HISTORY_LEN];
        history[6] = 0.01;
        registry.expect_mut::<ContactHistoryStore>("twist").contacts[owner].push((
            1 - owner as u32,
            history,
            false,
        ));
        step(&mut atoms, &registry, &table, &directed_pair(owner));
        let torque = registry.expect::<DemAtom>("twist").torque[0][0];
        torque
    };
    assert!(torque(0) < 0.0);
    assert_eq!(torque(0), torque(1));
}

#[test]
fn history_follows_the_contact_to_the_rank_that_now_owns_it() {
    let table = materials("mdr", None);
    let place = |atoms: &mut Atom| {
        for i in 0..atoms.len() {
            let along = if atoms.tag[i] == 0 { 0.0 } else { 0.00177 };
            atoms.pos[i] = [0.004 + NORMAL[0] * along, 0.006 + NORMAL[1] * along, 0.004];
            atoms.vel[i] = if atoms.tag[i] == 0 {
                [0.0; 3]
            } else {
                [0.008, 0.006, 0.0]
            };
        }
    };

    // Rank A owns tag 0 and evaluates the contact with a ghost of tag 1.
    let (mut a, _, a_registry, _) = pair().into_parts();
    place(&mut a);
    // SAFETY: the two rows stay in place; only the second becomes a ghost.
    unsafe { a.set_layout_unchecked(1, 1, 2) };
    for _ in 0..50 {
        step(&mut a, &a_registry, &table, &directed_pair(0));
    }

    // Rank B owns tag 1 and receives tag 0 as a border record.
    let (mut b, _, b_registry, _) = pair().into_parts();
    place(&mut b);
    let mut record = Vec::new();
    ParticleStore::new(&mut a, &a_registry)
        .pack_border(0, [0.0; 3], [0.0; 3], &mut record)
        .unwrap();
    ParticleStore::new(&mut b, &b_registry)
        .swap_remove(0)
        .unwrap();
    ParticleStore::new(&mut b, &b_registry)
        .append_ghost_records(&record, 1)
        .unwrap();
    assert_eq!((b.tag[0], b.tag[1]), (1, 0));

    for _ in 0..3 {
        let stayed = step(&mut a, &a_registry, &table, &directed_pair(0));
        let moved = step(&mut b, &b_registry, &table, &directed_pair(0));
        for d in 0..3 {
            assert!(
                (stayed[d] - moved[d]).abs() <= 1.0e-12 * stayed[0].abs(),
                "{stayed:?} vs {moved:?}"
            );
        }
    }
    let history = b_registry.expect::<ContactHistoryStore>("rank B");
    assert_eq!(history.contacts[0].len(), 1);
    assert!(
        history.contacts[1].is_empty(),
        "ghost rows must not keep history"
    );
}
