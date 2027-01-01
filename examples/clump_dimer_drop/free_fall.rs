//! Uniform gravity must move a clump at `g` without turning it, on any rank layout.

use dirt_core::prelude::*;
use dirt_test_utils::time_limit;
use std::collections::BTreeMap;
use std::process::Command;

const G: f64 = 9.81;
const DT: f64 = 1.0e-5;
const STEPS: usize = 5000;
const CASE: &str = "CLUMP_FREE_FALL_CONFIG";
const CLUMP_FIRST: &str = "CLUMP_FREE_FALL_CLUMP_FIRST";

const UNEQUAL_DIMER: &[([f64; 3], f64)] = &[([0.0; 3], 0.002), ([0.0018, 0.0, 0.0], 0.0015)];
const UNEQUAL_TRIMER: &[([f64; 3], f64)] = &[
    ([0.0; 3], 0.002),
    ([0.0018, 0.0, 0.0], 0.0015),
    ([0.0004, 0.0016, 0.0006], 0.001),
];
const SEPARATE_DIMER: &[([f64; 3], f64)] = &[([0.0; 3], 0.002), ([0.004, 0.0, 0.0], 0.001)];

/// Centre of the union of the spheres, by midpoint quadrature.
fn union_centre(spheres: &[([f64; 3], f64)]) -> [f64; 3] {
    const N: usize = 120;
    let low: [f64; 3] = std::array::from_fn(|d| {
        let edges = spheres.iter().map(|(c, r)| c[d] - r);
        edges.fold(f64::INFINITY, f64::min)
    });
    let cell: [f64; 3] = std::array::from_fn(|d| {
        let edges = spheres.iter().map(|(c, r)| c[d] + r);
        (edges.fold(f64::NEG_INFINITY, f64::max) - low[d]) / N as f64
    });
    let mut sum = [0.0; 3];
    let mut count = 0.0;
    for k in 0..N * N * N {
        let index = [k % N, k / N % N, k / (N * N)];
        let p: [f64; 3] = std::array::from_fn(|d| low[d] + (index[d] as f64 + 0.5) * cell[d]);
        if spheres
            .iter()
            .any(|(c, r)| (0..3).map(|d| (p[d] - c[d]).powi(2)).sum::<f64>() < r * r)
        {
            count += 1.0;
            (0..3).for_each(|d| sum[d] += p[d]);
        }
    }
    sum.map(|s| s / count)
}

/// A `[[group]]` that holds the larger sphere of [`UNEQUAL_DIMER`].
macro_rules! large_sphere {
    () => {
        r#"
[[group]]
name = "large"
region = { type = "block", min = [0.0, 0.0, 0.0], max = [0.03, 0.06, 0.06] }
"#
    };
}

struct Case {
    spheres: &'static [([f64; 3], f64)],
    ranks: usize,
    clump_first: bool,
    newton: bool,
    moving: bool,
    extra: &'static str,
}

impl Case {
    fn new(spheres: &'static [([f64; 3], f64)]) -> Self {
        Case {
            spheres,
            ranks: 1,
            clump_first: false,
            newton: true,
            moving: false,
            extra: "",
        }
    }

    fn config(&self) -> String {
        let centre = union_centre(self.spheres);
        let spheres: Vec<String> = self
            .spheres
            .iter()
            .map(|(c, radius)| {
                let offset: [f64; 3] = std::array::from_fn(|d| c[d] - centre[d]);
                format!("{{ offset = {offset:?}, radius = {radius} }}")
            })
            .collect();
        let insert = if self.moving {
            "count = 4\nvelocity = 0.4\nseed = 3"
        } else {
            "count = 1\nregion = { type = \"block\", min = [0.03, 0.03, 0.03], max = [0.030000001, 0.030000001, 0.030000001] }"
        };
        format!(
            r#"
[comm]
processors_x = {ranks}
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.06
y_low = 0.0
y_high = 0.06
z_low = 0.0
z_high = 0.06
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "periodic"

[neighbor]
skin_fraction = 1.2
bin_size = 0.005
newton = {newton}

[gravity]
gz = -{G}

[[dem.materials]]
name = "glass"
youngs_mod = 8.7e9
poisson_ratio = 0.3
restitution = 0.3
friction = 0.5

[[clump.definitions]]
name = "body"
spheres = [{spheres}]

[[clump.insert]]
definition = "body"
density = 2500.0
material = "glass"
{insert}

[[run]]
name = "fall"
dt = {DT}
steps = {STEPS}
thermo = {STEPS}

{extra}
"#,
            ranks = self.ranks,
            newton = self.newton,
            spheres = spheres.join(", "),
            extra = self.extra,
        )
    }

    fn run(&self) -> Vec<Motion> {
        let exe = std::env::current_exe().expect("test executable path");
        let mut command = if self.ranks == 1 {
            Command::new(exe)
        } else {
            let mut mpi = Command::new("mpirun");
            mpi.args(["-n", &self.ranks.to_string()]).arg(exe);
            mpi
        };
        command
            .args(["--exact", "child", "--ignored", "--nocapture"])
            .env(CASE, self.config());
        if self.clump_first {
            command.env(CLUMP_FIRST, "1");
        }
        let output = time_limit::output_without_files(&mut command);
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success(),
            "{text}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut samples: BTreeMap<usize, Vec<Vec<f64>>> = BTreeMap::new();
        for line in text.lines() {
            if let Some((_, row)) = line.split_once("BODY ") {
                let row: Vec<f64> = row.split(' ').map(|x| x.parse().unwrap()).collect();
                samples.entry(row[0] as usize).or_default().push(row);
            }
        }
        samples
            .into_values()
            .map(|mut rows| {
                rows.sort_by(|a, b| a[1].total_cmp(&b[1]));
                assert_eq!(rows.len(), 2, "each body is reported once per sample");
                let time = (rows[1][1] - rows[0][1]) * DT;
                Motion {
                    accel: std::array::from_fn(|d| (rows[1][3 + d] - rows[0][3 + d]) / time),
                    spin: (6..9).map(|d| rows[1][d].powi(2)).sum::<f64>().sqrt(),
                    changed_rank: rows[0][2] != rows[1][2],
                    wrapped: rows[1][9] != 0.0,
                }
            })
            .collect()
    }
}

#[derive(Debug)]
struct Motion {
    accel: [f64; 3],
    spin: f64,
    #[cfg_attr(not(feature = "mpi_backend"), allow(dead_code))]
    changed_rank: bool,
    wrapped: bool,
}

fn assert_motion(case: &Case, fall: f64) -> Vec<Motion> {
    let tolerance = f64::max(1.0e-9, 8.0 * Real::EPSILON as f64);
    let bodies = case.run();
    assert_eq!(bodies.len(), if case.moving { 4 } else { 1 });
    for body in &bodies {
        let error = body.accel[0].abs() + body.accel[1].abs() + (body.accel[2] + fall).abs();
        assert!(error < tolerance * G, "expected fall {fall}: {body:?}");
        assert!(body.spin < 1.0e-12, "{body:?}");
    }
    bodies
}

fn report(bodies: Res<MultisphereBodyStore>, comm: Res<CommResource>, mut step: Local<usize>) {
    *step += 1;
    if *step != 1 && *step != STEPS {
        return;
    }
    for b in &bodies.bodies {
        let wrapped = b.image.iter().any(|&i| i != 0) as u8;
        let state: Vec<String> = b
            .com_vel
            .iter()
            .chain(&b.omega)
            .map(|x| format!("{x:e}"))
            .collect();
        println!(
            "\nBODY {} {} {} {} {wrapped}",
            b.id,
            *step,
            comm.rank(),
            state.join(" ")
        );
    }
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
        output_dir: None,
    });
    app.add_plugins(CorePlugins)
        .add_plugins(GranularDefaultPlugins);
    if std::env::var_os(CLUMP_FIRST).is_some() {
        app.add_plugins(ClumpPlugin)
            .add_plugins(FixesPlugin)
            .add_plugins(SoilFixesPlugin)
            .add_plugins(GravityPlugin);
    } else {
        app.add_plugins(GravityPlugin)
            .add_plugins(SoilFixesPlugin)
            .add_plugins(FixesPlugin)
            .add_plugins(ClumpPlugin);
    }
    app.add_update_system(report, ParticleSimScheduleSet::PostFinalIntegration);
    app.start();
}

#[test]
fn clumps_fall_without_turning() {
    for spheres in [SEPARATE_DIMER, UNEQUAL_DIMER, UNEQUAL_TRIMER] {
        assert_motion(&Case::new(spheres), G);
    }
}

#[test]
fn plugin_order_and_newton_do_not_matter() {
    for (clump_first, newton) in [(true, true), (false, false)] {
        let case = Case {
            clump_first,
            newton,
            ..Case::new(UNEQUAL_DIMER)
        };
        assert_motion(&case, G);
    }
}

#[test]
fn clumps_fall_without_turning_across_periodic_faces() {
    let case = Case {
        moving: true,
        ..Case::new(UNEQUAL_TRIMER)
    };
    assert!(assert_motion(&case, G).iter().any(|b| b.wrapped));
}

#[cfg(feature = "mpi_backend")]
#[test]
fn clumps_fall_without_turning_across_ranks() {
    for (ranks, newton) in [(2, true), (2, false), (3, true)] {
        let case = Case {
            ranks,
            moving: true,
            newton,
            ..Case::new(UNEQUAL_TRIMER)
        };
        let bodies = assert_motion(&case, G);
        assert!(bodies.iter().any(|b| b.changed_rank), "{bodies:?}");
        assert!(bodies.iter().any(|b| b.wrapped), "{bodies:?}");
    }
}

#[test]
fn fixes_that_hold_a_clump_also_hold_its_weight() {
    for extra in [
        "[[freeze]]\ngroup = \"all\"",
        "[[setforce]]\ngroup = \"all\"",
        "[[move_linear]]\ngroup = \"all\"",
        "[[pin]]\ngroup = \"all\"",
    ] {
        for clump_first in [false, true] {
            let case = Case {
                extra,
                clump_first,
                ..Case::new(UNEQUAL_DIMER)
            };
            assert_motion(&case, 0.0);
        }
    }
}

#[test]
fn cundall_damping_scales_the_weight_without_turning_the_clump() {
    let case = Case {
        extra: "[[cundall]]\ngroup = \"all\"\ngamma_l = 0.8",
        ..Case::new(UNEQUAL_DIMER)
    };
    assert_motion(&case, 0.2 * G);
}

#[test]
fn holding_one_sphere_removes_only_its_share_of_the_weight() {
    let small_share = 1.5_f64.powi(3) / (2.0_f64.powi(3) + 1.5_f64.powi(3));
    for extra in [
        concat!(large_sphere!(), "[[freeze]]\ngroup = \"large\""),
        concat!(large_sphere!(), "[[pin]]\ngroup = \"large\""),
    ] {
        let case = Case {
            extra,
            ..Case::new(UNEQUAL_DIMER)
        };
        assert_motion(&case, small_share * G);
    }
}

#[test]
fn setforce_replaces_every_other_force_on_a_clump() {
    let ranks: &[usize] = if cfg!(feature = "mpi_backend") {
        &[1, 2, 4]
    } else {
        &[1]
    };
    for extra in [
        "[[setforce]]\ngroup = \"all\"\n\n[[addforce]]\ngroup = \"all\"\nfx = 1.0e-4\nfz = -3.0e-4",
        concat!(
            large_sphere!(),
            "[[setforce]]\ngroup = \"all\"\n\n[[addforce]]\ngroup = \"large\"\nfy = 2.0e-4"
        ),
    ] {
        for clump_first in [false, true] {
            for &ranks in ranks {
                let case = Case {
                    extra,
                    clump_first,
                    ranks,
                    ..Case::new(UNEQUAL_DIMER)
                };
                assert_motion(&case, 0.0);
            }
        }
    }
}
