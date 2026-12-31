#![cfg(feature = "mpi_backend")]

use dirt_core::{dirt_bond::BondMetrics, prelude::*};
use soil_core::{finalize_mpi, CommunicationPlugin};
use std::process::Command;

const CHILD: &str = "DIRT_BOND_BREAKAGE_CHILD";

fn report_counts() {
    let mut app = App::new();
    app.add_resource(Config::from_str("[comm]"));
    app.add_plugins(CommunicationPlugin);
    let comm = app.get_resource_ref::<CommResource>().unwrap();
    println!("rank-test size={}", comm.size());
    let rank = comm.rank() as usize;
    let metrics = BondMetrics {
        total_bonds_broken: rank,
        ..Default::default()
    };
    let total = metrics.global_bonds_broken(&comm);
    println!(
        "rank={rank} local={} total={total}",
        metrics.total_bonds_broken
    );
}

fn run(size: usize) -> Vec<String> {
    let output = Command::new("mpirun")
        .args([
            "--timeout",
            "60",
            "--oversubscribe",
            "-np",
            &size.to_string(),
        ])
        .arg(std::env::current_exe().unwrap())
        .arg("--nocapture")
        .env(CHILD, "1")
        .output()
        .expect("launch mpirun");
    let stdout = String::from_utf8(output.stdout).unwrap();
    print!("{stdout}");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut rows = Vec::new();
    let mut reported = 0;
    for line in stdout.lines() {
        if let Some(n) = line.strip_prefix("rank-test size=") {
            assert_eq!(n.parse::<usize>().unwrap(), size);
            reported += 1;
        }
        if line.starts_with("rank=") {
            rows.push(line.to_owned());
        }
    }
    assert_eq!(reported, size);
    rows.sort();
    rows
}

#[test]
fn broken_bonds_sum_on_every_rank() {
    if std::env::var_os(CHILD).is_some() {
        report_counts();
        finalize_mpi();
        return;
    }
    for (size, rows) in [(2, run(2)), (4, run(4))] {
        let total: usize = (0..size).sum();
        let expected: Vec<_> = (0..size)
            .map(|rank| format!("rank={rank} local={rank} total={total}"))
            .collect();
        assert_eq!(rows, expected);
    }
}
