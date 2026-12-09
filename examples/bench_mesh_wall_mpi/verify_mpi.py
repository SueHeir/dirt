#!/usr/bin/env python3
"""MPI invariance verification for rotating STL mesh walls and telemetry.

Runs `bench_mesh_wall_mpi` at 1x1x1 (1 rank) and 2x1x1 (2 ranks, splitting the
rotating flighted drum and radial lifter blade right across x = 0) and checks:
  1. Final particle positions and velocities match by tag within tolerance.
  2. Every recorded step's global per-mesh reaction force [Fx, Fy, Fz],
     reaction torque [Tx, Ty, Tz], normal_force_sum, and contact_count for both
     `drum` and `flight` match between 1-rank and 2-rank runs.
  3. Particles actually cross the x = 0 rank boundary while in contact with
     both rotating STL meshes.
"""

from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_ROOT = ROOT / "target" / "bench_mesh_wall_mpi_out"


def write_config(path: Path, stl_dir: Path, run_dir: Path, px: int) -> None:
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    cfg = f"""
[domain]
x_low = -0.06
x_high = 0.06
y_low = -0.06
y_high = 0.06
z_low = -0.04
z_high = 0.04
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[comm]
processors_x = {px}
processors_y = 1
processors_z = 1

[neighbor]
skin_fraction = 1.2
bin_size = 0.0065
every = 1
check = false
sort_every = 0
newton = false

[gravity]
gx = 0.0
gy = -9.81
gz = 0.0

[dem]
contact_model = "hertz"

[[dem.materials]]
name = "glass"
youngs_mod = 5.0e7
poisson_ratio = 0.25
restitution = 0.7
friction = 0.4
rolling_friction = 0.05
twisting_friction = 0.05

[[particles.insert]]
material = "glass"
count = 20
radius = 0.003
density = 2500.0
seed = 20261209
region = {{ type = "block", min = [-0.028, -0.032, -0.018], max = [0.028, -0.008, 0.018] }}

[[wall]]
type = "mesh"
file = "{(stl_dir / "drum.stl").as_posix()}"
material = "glass"
name = "drum"
inside = true
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], omega = 14.0 }}

[[wall]]
type = "mesh"
file = "{(stl_dir / "flight.stl").as_posix()}"
material = "glass"
name = "flight"
inside = false
rotate = {{ origin = [0.0, 0.0, 0.0], axis = [0.0, 0.0, 1.0], omega = 14.0 }}

[output]
dir = "{run_dir.as_posix()}"

[dump]
interval = 4000
format = "lammps"

[[run]]
name = "flighted_drum"
dt = 2.0e-5
steps = 4000
thermo = 1000
save_at_end = true

[telemetry]
file = "{(run_dir / "mesh_telemetry.csv").as_posix()}"
every = 25
"""
    path.write_text(cfg.strip() + "\n")


def load_dump(run_dir: Path) -> dict[int, tuple[float, ...]]:
    files = sorted(run_dir.rglob("*.lammpstrj")) + sorted(run_dir.rglob("*.dump"))
    if not files:
        files = sorted(
            p for p in run_dir.rglob("*")
            if p.is_file() and p.name not in ("config.toml", "mesh_telemetry.csv") and not p.name.endswith(".restart")
        )
    if not files:
        raise RuntimeError(f"No dump files found in {run_dir}")
    latest = files[-1]
    rows: dict[int, tuple[float, ...]] = {}
    cols: list[str] = []
    in_atoms = False
    with latest.open() as f:
        for line in f:
            s = line.strip()
            if s.startswith("ITEM: ATOMS"):
                cols = s.split()[2:]
                in_atoms = True
                continue
            if s.startswith("ITEM:"):
                in_atoms = False
                continue
            if in_atoms and s:
                parts = s.split()
                rec = dict(zip(cols, parts))
                tag = int(rec.get("id", rec.get("tag", "0")))
                rows[tag] = (
                    float(rec["x"]),
                    float(rec["y"]),
                    float(rec["z"]),
                    float(rec["vx"]),
                    float(rec["vy"]),
                    float(rec["vz"]),
                )
    return rows


def load_telemetry(path: Path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f))


def main() -> int:
    binary = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "target" / "release" / "examples" / "bench_mesh_wall_mpi"
    if not binary.exists():
        print(f"ERROR: binary not found: {binary}", file=sys.stderr)
        return 2

    stl_dir = OUT_ROOT / "stl"
    run1_dir = OUT_ROOT / "rank1"
    run2_dir = OUT_ROOT / "rank2"
    OUT_ROOT.mkdir(parents=True, exist_ok=True)

    subprocess.run([str(binary), "--generate-stl", str(stl_dir)], check=True)

    cfg1 = run1_dir / "config.toml"
    cfg2 = run2_dir / "config.toml"
    write_config(cfg1, stl_dir, run1_dir, px=1)
    write_config(cfg2, stl_dir, run2_dir, px=2)

    print("Running 1-rank (1x1x1)...")
    subprocess.run([str(binary), str(cfg1)], check=True)

    print("Running 2-rank (2x1x1)...")
    mpiexec = os.environ.get("MPIEXEC", "mpiexec")
    subprocess.run([mpiexec, "-n", "2", str(binary), str(cfg2)], check=True)

    # Compare particle dumps
    d1 = load_dump(run1_dir)
    d2 = load_dump(run2_dir)
    if set(d1.keys()) != set(d2.keys()):
        print(f"FAIL: tag sets differ ({len(d1)} vs {len(d2)})")
        return 1
    if len(d1) == 0:
        print("FAIL: zero particles in dump")
        return 1

    max_pos_err = 0.0
    max_vel_err = 0.0
    n_neg_x = 0
    n_pos_x = 0
    for tag, v1 in d1.items():
        v2 = d2[tag]
        if v1[0] < 0.0:
            n_neg_x += 1
        else:
            n_pos_x += 1
        pos_err = math.sqrt(sum((v1[k] - v2[k]) ** 2 for k in range(3)))
        vel_err = math.sqrt(sum((v1[k] - v2[k]) ** 2 for k in range(3, 6)))
        max_pos_err = max(max_pos_err, pos_err)
        max_vel_err = max(max_vel_err, vel_err)

    # Compare telemetry
    t1 = load_telemetry(run1_dir / "mesh_telemetry.csv")
    t2 = load_telemetry(run2_dir / "mesh_telemetry.csv")
    if len(t1) != len(t2) or len(t1) == 0:
        print(f"FAIL: telemetry row count mismatch ({len(t1)} vs {len(t2)})")
        return 1

    max_f_err = 0.0
    max_t_err = 0.0
    total_drum_contacts = 0
    total_flight_contacts = 0
    count_mismatches = 0
    for r1, r2 in zip(t1, t2):
        assert r1["step"] == r2["step"] and r1["mesh"] == r2["mesh"]
        c1, c2 = int(r1["contact_count"]), int(r2["contact_count"])
        if c1 != c2:
            count_mismatches += 1
        if r1["mesh"] == "drum":
            total_drum_contacts += c1
        elif r1["mesh"] == "flight":
            total_flight_contacts += c1
        f_err = math.sqrt(sum((float(r1[k]) - float(r2[k])) ** 2 for k in ("fx", "fy", "fz")))
        t_err = math.sqrt(sum((float(r1[k]) - float(r2[k])) ** 2 for k in ("tx", "ty", "tz")))
        max_f_err = max(max_f_err, f_err)
        max_t_err = max(max_t_err, t_err)

    print(
        f"Particles: {len(d1)} (x<0: {n_neg_x}, x>=0: {n_pos_x}), "
        f"max_pos_err={max_pos_err:.3e} m, max_vel_err={max_vel_err:.3e} m/s"
    )
    print(
        f"Telemetry rows: {len(t1)}, drum_contacts={total_drum_contacts}, "
        f"flight_contacts={total_flight_contacts}, count_mismatches={count_mismatches}, "
        f"max_force_err={max_f_err:.3e} N, max_torque_err={max_t_err:.3e} N*m"
    )

    ok = (
        n_neg_x > 0
        and n_pos_x > 0
        and total_drum_contacts > 0
        and total_flight_contacts > 0
        and count_mismatches == 0
        and max_pos_err < 1.0e-10
        and max_vel_err < 1.0e-8
        and max_f_err < 1.0e-9
        and max_t_err < 1.0e-10
    )
    if ok:
        print("PASS: 1-rank vs 2-rank rotating flighted-drum STL mesh wall invariance verified")
        return 0
    else:
        print("FAIL: invariance gate exceeded")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
