#!/usr/bin/env python3
"""
LAMMPS GRANULAR / RIGID / BPM live head-to-head parity & MPI strong-scaling harness.

Compares DIRT (`bench_lammps_head_to_head`) directly against local LAMMPS
(`~/.local/bin/lmp`) on three identical canonical cases:

  1. granular_pour — Hertz–Tsuji–Mindlin granular pour & packing under gravity
  2. rotating_drum — Rotating cylindrical drum with multi-sphere rigid clumps
  3. bpm_tension   — Bonded-particle uniaxial tension & brittle fracture

For each case, both solvers start from the EXACT SAME generated initial state
(positions, velocities, radii, clump COMs/orientations, bond topology), run the
identical contact/rigid/bond equations with the same timestep and MPI processor
decomposition, and are compared on:
  - Physics parity (time-series trajectories + final/peak observables vs pass bands)
  - Throughput (atom-steps/sec) and MPI strong scaling across 1, 2, 4, 8 ranks.

Usage:
    $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py generate
    $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py parity
    $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py scaling
    $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py graph
    $BENCH_PYTHON examples/bench_lammps_head_to_head/sweep.py all
"""

import csv
import json
import math
import os
import platform
import random
import re
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
RUNS_DIR = os.path.join(SCRIPT_DIR, "runs")
DATA_DIR = os.path.join(SCRIPT_DIR, "data")
PLOT_DIR = os.path.join(SCRIPT_DIR, "plots")

DIRT_BIN = os.environ.get(
    "H2H_DIRT_BIN",
    os.path.join(REPO_ROOT, "target", "release", "examples", "bench_lammps_head_to_head"),
)
LMP_BIN = os.environ.get("H2H_LMP_BIN", os.path.expanduser("~/.local/bin/lmp"))
MPI_RANKS = [int(x) for x in os.environ.get("H2H_RANKS", "1,2,4,8").split(",")]
SCALING_REPS = int(os.environ.get("H2H_REPS", "1"))

# OpenMPI shared-memory BTL avoids noisy TCP interface warnings on single-node HPC
MPI_ENV = dict(os.environ)
MPI_ENV["OMPI_MCA_btl"] = "self,vader"
MPI_ENV["OMP_NUM_THREADS"] = "1"

# ── Shared physical constants ────────────────────────────────────────────────

# Case 1: Granular pour/packing
C1_R = 0.002        # m
C1_D = 2.0 * C1_R   # 4 mm
C1_RHO = 2500.0     # kg/m^3
C1_E = 5.0e7        # Pa
C1_NU = 0.3
C1_COR = 0.5        # Tsuji restitution input
C1_MU = 0.3
C1_G = 9.81
C1_DT = 1.0e-5
C1_MASS = C1_RHO * (4.0 / 3.0) * math.pi * C1_R**3

# Case 2: Rotating drum with multi-sphere rigid dimers (non-overlapping touching)
C2_R = 0.002        # sub-sphere radius (m)
C2_RHO = 2500.0     # kg/m^3
C2_E = 5.0e7        # Pa
C2_NU = 0.3
C2_COR = 0.5
C2_MU = 0.5
C2_G = 9.81
C2_R_DRUM = 0.05    # m
C2_OMEGA = 3.0      # rad/s (+z CCW)
C2_DT = 1.0e-5
C2_SUB_MASS = C2_RHO * (4.0 / 3.0) * math.pi * C2_R**3

# Case 3: BPM uniaxial tension/breakage (3D SC bar)
C3_R = 0.001        # m
C3_D0 = 0.002       # lattice spacing = 2R
C3_RHO = 2500.0     # kg/m^3
C3_KN = 1.0e6       # N/m
C3_GAMMA = 2.0      # N*s/m
C3_ECRIT = 0.01     # 1% critical tensile strain
C3_DT = 2.0e-7      # s
C3_VPULL = 0.25     # m/s


def decomp_for(case_name, ranks):
    """Balanced MPI processor grid tailored to each case's geometry."""
    if case_name == "granular_pour":
        # Periodic x, y; bed sits at bottom of z -> decompose in x, y only
        return {1: (1, 1, 1), 2: (2, 1, 1), 4: (2, 2, 1), 8: (4, 2, 1)}[ranks]
    elif case_name == "rotating_drum":
        # Periodic z drum axis -> decompose along z for exact load balance
        return {1: (1, 1, 1), 2: (1, 1, 2), 4: (1, 1, 4), 8: (1, 1, 8)}[ranks]
    elif case_name == "bpm_tension":
        # Long bar along x -> decompose along x (and y for 8)
        return {1: (1, 1, 1), 2: (2, 1, 1), 4: (4, 1, 1), 8: (4, 2, 1)}[ranks]
    raise ValueError(case_name)


# ── Initial state generators (matched between DIRT and LAMMPS) ───────────────

def gen_case1_state(nx, ny, nz, seed=42):
    """Jittered non-overlapping 3D lattice suspended above z=0."""
    rng = random.Random(seed)
    sp = 0.0046  # > 2*R = 0.0040, leaves 0.6 mm clearance for jitter
    jitter = 0.00022
    lx = nx * sp
    ly = ny * sp
    z0 = 0.008
    lz = z0 + nz * sp + 0.03
    particles = []
    for iz in range(nz):
        for iy in range(ny):
            for ix in range(nx):
                x = (ix + 0.5) * sp + rng.uniform(-jitter, jitter)
                y = (iy + 0.5) * sp + rng.uniform(-jitter, jitter)
                z = z0 + (iz + 0.5) * sp + rng.uniform(-jitter, jitter)
                vx = rng.uniform(-0.05, 0.05)
                vy = rng.uniform(-0.05, 0.05)
                vz = rng.uniform(-0.05, 0.05)
                particles.append((x, y, z, vx, vy, vz))
    return lx, ly, lz, particles


def write_case1_files(case_dir, lx, ly, lz, particles, steps, record_every, px, py, pz, neigh_every):
    os.makedirs(case_dir, exist_ok=True)
    # 1. DIRT CSV
    csv_path = os.path.join(case_dir, "init.csv")
    with open(csv_path, "w") as f:
        f.write("x,y,z,vx,vy,vz\n")
        for x, y, z, vx, vy, vz in particles:
            f.write(f"{x:.12e},{y:.12e},{z:.12e},{vx:.12e},{vy:.12e},{vz:.12e}\n")

    # 2. LAMMPS data file (atom_style sphere: id type diameter density x y z)
    data_path = os.path.join(case_dir, "init.data")
    with open(data_path, "w") as f:
        f.write("LAMMPS granular pour matched init\n\n")
        f.write(f"{len(particles)} atoms\n1 atom types\n\n")
        f.write(f"0.0 {lx:.12e} xlo xhi\n0.0 {ly:.12e} ylo yhi\n0.0 {lz:.12e} zlo zhi\n\n")
        f.write("Atoms # sphere\n\n")
        for idx, (x, y, z, _, _, _) in enumerate(particles, start=1):
            f.write(f"{idx} 1 {C1_D:.12e} {C1_RHO:.12e} {x:.12e} {y:.12e} {z:.12e}\n")
        f.write("\nVelocities\n\n")
        for idx, (_, _, _, vx, vy, vz) in enumerate(particles, start=1):
            f.write(f"{idx} {vx:.12e} {vy:.12e} {vz:.12e} 0.0 0.0 0.0\n")

    # 3. DIRT config.toml
    dirt_out = os.path.join(case_dir, "dirt_out")
    os.makedirs(dirt_out, exist_ok=True)
    toml_path = os.path.join(case_dir, "config.toml")
    with open(toml_path, "w") as f:
        f.write(f"""[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = 0.0
x_high = {lx:.12e}
y_low = 0.0
y_high = {ly:.12e}
z_low = 0.0
z_high = {lz:.12e}
boundary_x = "periodic"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = 0.005
every = {neigh_every}

[gravity]
gz = -{C1_G}

[dem]
contact_model = "hertz"

[[dem.materials]]
name = "glass"
youngs_mod = {C1_E:.6e}
poisson_ratio = {C1_NU}
restitution = {C1_COR}
friction = {C1_MU}

[[particles.insert]]
source = "file"
file = "{csv_path}"
format = "csv"
material = "glass"
radius = {C1_R}
density = {C1_RHO}
columns = {{ x = 0, y = 1, z = 2, vx = 3, vy = 4, vz = 5 }}

[[wall]]
type = "plane"
point_x = 0.0
point_y = 0.0
point_z = 0.0
normal_x = 0.0
normal_y = 0.0
normal_z = 1.0
material = "glass"

[output]
dir = "{dirt_out}"

[run]
dt = {C1_DT:.6e}
steps = {steps}
thermo = {max(steps, 100000)}

[benchmark]
mode = "granular_pour"
record_every = {record_every}
""")

    # 4. LAMMPS input script
    lmp_out = os.path.join(case_dir, "lmp_out")
    os.makedirs(lmp_out, exist_ok=True)
    trace_block = ""
    if record_every > 0:
        trace_file = os.path.join(lmp_out, "trace.dat")
        trace_block = f"""
compute zmax all reduce max z
compute zmean all reduce ave z
compute ket all ke
compute ker all erotate/sphere
variable pe_i atom {C1_MASS:.12e}*{C1_G}*z
compute pe_tot all reduce sum v_pe_i
variable tnow equal step*dt
variable ntot equal count(all)
fix trace all print {record_every} "$(step),$(v_tnow:%.8e),$(v_ntot:%.0f),$(c_zmean:%.8e),$(c_zmax:%.8e),$(c_ket:%.8e),$(c_ker:%.8e),$(c_pe_tot:%.8e)" file "{trace_file}" screen no title "step,t,n_atoms,z_mean,z_max,ke_trans,ke_rot,pe_grav"
"""
    lmp_in = os.path.join(case_dir, "in.lammps")
    with open(lmp_in, "w") as f:
        f.write(f"""units si
atom_style sphere
boundary p p f
newton on
comm_modify vel yes
processors {px} {py} {pz}
read_data "{data_path}"
neighbor 0.0008 bin
neigh_modify delay 0 every {neigh_every} check yes
pair_style granular
pair_coeff 1 1 hertz/material {C1_E:.6e} {C1_COR} {C1_NU} tangential mindlin NULL 1.0 {C1_MU} damping tsuji rolling none twisting none
fix floor all wall/gran granular hertz/material {C1_E:.6e} {C1_COR} {C1_NU} tangential mindlin NULL 1.0 {C1_MU} damping tsuji rolling none twisting none zplane 0.0 NULL
fix grav all gravity {C1_G} vector 0.0 0.0 -1.0
fix nve all nve/sphere
timestep {C1_DT:.6e}
thermo_style custom step atoms ke
thermo {max(steps, 100000)}
{trace_block}
run {steps}
""")


def gen_case2_state(n_clumps_target, lz, seed=42):
    """Non-overlapping dimer COMs packed cleanly inside the lower half of the drum."""
    rng = random.Random(seed)
    # Dimer spans [-2R, +2R] along x (length 4R = 0.008 m) and [-R, +R] along y, z (0.004 m)
    dx = 0.0086
    dy = 0.0046
    dz = 0.0046
    # Leave safe margin from cylinder wall R_drum = 0.05
    r_safe = C2_R_DRUM - 0.005
    candidates = []
    nz = max(1, int(lz / dz))
    dz_actual = lz / nz
    nx_half = int(r_safe / dx) + 1
    ny_half = int(r_safe / dy) + 1
    for iz in range(nz):
        z = (iz + 0.5) * dz_actual
        for iy in range(-ny_half, ny_half + 1):
            y = iy * dy
            if y > 0.015:  # fill lower ~65% of drum
                continue
            for ix in range(-nx_half, nx_half + 1):
                x = ix * dx
                # Check both sub-sphere outer edges (x +/- 0.004, y +/- 0.002) inside r_safe
                if (abs(x) + 0.004) ** 2 + (abs(y) + 0.002) ** 2 < r_safe**2:
                    candidates.append((x, y, z))
    # Sort bottom-to-top so every z-slice is equally populated
    candidates.sort(key=lambda p: (p[1], p[2], p[0]))
    if len(candidates) < n_clumps_target:
        raise RuntimeError(
            f"Only {len(candidates)} clump slots fit in lz={lz} (requested {n_clumps_target})"
        )
    # Strided/layer selection across z for uniform axial load balance
    selected = candidates[:n_clumps_target]
    clumps = []
    for x, y, z in selected:
        vx = rng.uniform(-0.02, 0.02)
        vy = rng.uniform(-0.02, 0.02)
        vz = rng.uniform(-0.02, 0.02)
        clumps.append((x, y, z, vx, vy, vz))
    return clumps


def write_case2_files(case_dir, lz, clumps, steps, record_every, px, py, pz, neigh_every):
    os.makedirs(case_dir, exist_ok=True)
    # 1. DIRT clump CSV
    csv_path = os.path.join(case_dir, "clumps.csv")
    with open(csv_path, "w") as f:
        f.write("x,y,z,vx,vy,vz\n")
        for x, y, z, vx, vy, vz in clumps:
            f.write(f"{x:.12e},{y:.12e},{z:.12e},{vx:.12e},{vy:.12e},{vz:.12e}\n")

    # 2. LAMMPS data file (atom_style bpm/sphere: id mol type diam density x y z)
    # Two touching sub-spheres per clump at offset (-C2_R, 0, 0) and (+C2_R, 0, 0)
    data_path = os.path.join(case_dir, "init.data")
    n_atoms = 2 * len(clumps)
    diam = 2.0 * C2_R
    box_r = C2_R_DRUM + 0.01
    with open(data_path, "w") as f:
        f.write("LAMMPS rotating drum rigid dimers matched init\n\n")
        f.write(f"{n_atoms} atoms\n1 atom types\n\n")
        f.write(
            f"{-box_r:.12e} {box_r:.12e} xlo xhi\n"
            f"{-box_r:.12e} {box_r:.12e} ylo yhi\n"
            f"0.0 {lz:.12e} zlo zhi\n\n"
        )
        f.write("Atoms # bpm/sphere\n\n")
        aid = 1
        for mol_id, (x, y, z, _, _, _) in enumerate(clumps, start=1):
            f.write(f"{aid} {mol_id} 1 {diam:.12e} {C2_RHO:.12e} {x - C2_R:.12e} {y:.12e} {z:.12e}\n")
            aid += 1
            f.write(f"{aid} {mol_id} 1 {diam:.12e} {C2_RHO:.12e} {x + C2_R:.12e} {y:.12e} {z:.12e}\n")
            aid += 1
        f.write("\nVelocities\n\n")
        aid = 1
        for _, _, _, vx, vy, vz in clumps:
            f.write(f"{aid} {vx:.12e} {vy:.12e} {vz:.12e} 0.0 0.0 0.0\n")
            aid += 1
            f.write(f"{aid} {vx:.12e} {vy:.12e} {vz:.12e} 0.0 0.0 0.0\n")
            aid += 1

    # 3. DIRT config.toml
    dirt_out = os.path.join(case_dir, "dirt_out")
    os.makedirs(dirt_out, exist_ok=True)
    toml_path = os.path.join(case_dir, "config.toml")
    with open(toml_path, "w") as f:
        f.write(f"""[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = {-box_r:.12e}
x_high = {box_r:.12e}
y_low = {-box_r:.12e}
y_high = {box_r:.12e}
z_low = 0.0
z_high = {lz:.12e}
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "periodic"

[neighbor]
skin_fraction = 1.2
bin_size = 0.005
every = {neigh_every}

[gravity]
gx = 0.0
gy = -{C2_G}
gz = 0.0

[dem]
contact_model = "hertz"

[[dem.materials]]
name = "glass"
youngs_mod = {C2_E:.6e}
poisson_ratio = {C2_NU}
restitution = {C2_COR}
friction = {C2_MU}

[[clump.definitions]]
name = "dimer"
spheres = [
    {{ offset = [{-C2_R:.12e}, 0.0, 0.0], radius = {C2_R:.12e} }},
    {{ offset = [{C2_R:.12e}, 0.0, 0.0], radius = {C2_R:.12e} }},
]

[output]
dir = "{dirt_out}"

[run]
dt = {C2_DT:.6e}
steps = {steps}
thermo = {max(steps, 100000)}

[benchmark]
mode = "rotating_drum"
record_every = {record_every}
clump_csv = "{csv_path}"
clump_def = "dimer"
clump_material = "glass"
clump_density = {C2_RHO}
drum_radius = {C2_R_DRUM}
drum_omega = {C2_OMEGA}
drum_material = "glass"
""")

    # 4. LAMMPS input script
    lmp_out = os.path.join(case_dir, "lmp_out")
    os.makedirs(lmp_out, exist_ok=True)
    trace_block = ""
    if record_every > 0:
        trace_file = os.path.join(lmp_out, "trace.dat")
        trace_block = f"""
compute com all com
variable comx equal c_com[1]
variable comy equal c_com[2]
variable angdeg equal "atan2(v_comx,-v_comy)*180.0/PI"
variable ke_i atom 0.5*{C2_SUB_MASS:.12e}*(vx*vx+vy*vy+vz*vz)
compute ket all reduce sum v_ke_i
compute ker all erotate/sphere
variable tnow equal step*dt
variable ntot equal count(all)
fix trace all print {record_every} "$(step),$(v_tnow:%.8e),$(v_ntot:%.0f),$(v_comx:%.8e),$(v_comy:%.8e),$(v_angdeg:%.6f),$(c_ket:%.8e),$(c_ker:%.8e)" file "{trace_file}" screen no title "step,t,n_atoms,com_x,com_y,angle_deg,ke_trans,ke_rot"
"""
    lmp_in = os.path.join(case_dir, "in.lammps")
    with open(lmp_in, "w") as f:
        f.write(f"""units si
atom_style bpm/sphere
boundary f f p
newton on
comm_modify vel yes
processors {px} {py} {pz}
read_data "{data_path}"
neighbor 0.0008 bin
neigh_modify delay 0 every {neigh_every} check yes exclude molecule/intra all
pair_style granular
pair_coeff 1 1 hertz/material {C2_E:.6e} {C2_COR} {C2_NU} tangential mindlin NULL 1.0 {C2_MU} damping tsuji rolling none twisting none
variable theta equal "{C2_OMEGA}*step*dt"
region drum cylinder z 0.0 0.0 {C2_R_DRUM:.12e} INF INF side in rotate v_theta 0.0 0.0 0.0 0.0 0.0 1.0
fix drumwall all wall/gran/region granular hertz/material {C2_E:.6e} {C2_COR} {C2_NU} tangential mindlin NULL 1.0 {C2_MU} damping tsuji rolling none twisting none region drum
fix grav all gravity {C2_G} vector 0.0 -1.0 0.0
fix rig all rigid/small molecule
timestep {C2_DT:.6e}
thermo_style custom step atoms
thermo {max(steps, 100000)}
{trace_block}
run {steps}
""")


def gen_case3_state(nx, ny, nz):
    """3D simple-cubic bonded bar with nearest-neighbor bonds."""
    atoms = []
    idx_map = {}
    aid = 1
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                x = ix * C3_D0
                y = iy * C3_D0
                z = iz * C3_D0
                atoms.append((aid, x, y, z))
                idx_map[(ix, iy, iz)] = aid
                aid += 1
    bonds = []
    bid = 1
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                a = idx_map[(ix, iy, iz)]
                for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                    nb = (ix + dx, iy + dy, iz + dz)
                    if nb in idx_map:
                        bonds.append((bid, a, idx_map[nb]))
                        bid += 1
    l0 = (nx - 1) * C3_D0
    return l0, atoms, bonds


def write_case3_files(case_dir, nx, ny, nz, l0, atoms, bonds, steps, record_every, px, py, pz, neigh_every):
    os.makedirs(case_dir, exist_ok=True)
    # 1. DIRT CSV (0-based tags in DIRT match 1-based IDs in LAMMPS data file)
    csv_path = os.path.join(case_dir, "init.csv")
    with open(csv_path, "w") as f:
        f.write("x,y,z\n")
        for _, x, y, z in atoms:
            f.write(f"{x:.12e},{y:.12e},{z:.12e}\n")

    # 2. LAMMPS data file (used by LAMMPS directly AND for exact bond list)
    data_path = os.path.join(case_dir, "init.data")
    xlo, xhi = -0.005, l0 + 0.015
    ylo, yhi = -0.005, (ny - 1) * C3_D0 + 0.005
    zlo, zhi = -0.005, (nz - 1) * C3_D0 + 0.005
    diam = 2.0 * C3_R
    with open(data_path, "w") as f:
        f.write("LAMMPS BPM uniaxial tension matched init\n\n")
        f.write(f"{len(atoms)} atoms\n{len(bonds)} bonds\n1 atom types\n1 bond types\n\n")
        f.write(
            f"{xlo:.12e} {xhi:.12e} xlo xhi\n"
            f"{ylo:.12e} {yhi:.12e} ylo yhi\n"
            f"{zlo:.12e} {zhi:.12e} zlo zhi\n\n"
        )
        f.write("Atoms # bpm/sphere\n\n")
        for aid, x, y, z in atoms:
            f.write(f"{aid} 1 1 {diam:.12e} {C3_RHO:.12e} {x:.12e} {y:.12e} {z:.12e}\n")
        f.write("\nBonds\n\n")
        for bid, a, b in bonds:
            f.write(f"{bid} 1 {a} {b}\n")

    left_cut = 0.5 * C3_D0
    right_cut = l0 - 0.5 * C3_D0

    # 3. DIRT config.toml
    dirt_out = os.path.join(case_dir, "dirt_out")
    os.makedirs(dirt_out, exist_ok=True)
    toml_path = os.path.join(case_dir, "config.toml")
    with open(toml_path, "w") as f:
        f.write(f"""[comm]
processors_x = {px}
processors_y = {py}
processors_z = {pz}

[domain]
x_low = {xlo:.12e}
x_high = {xhi:.12e}
y_low = {ylo:.12e}
y_high = {yhi:.12e}
z_low = {zlo:.12e}
z_high = {zhi:.12e}
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = 0.004
every = {neigh_every}
sort_every = 0

[dem]
contact_model = "hertz"

[[dem.materials]]
name = "bpm"
youngs_mod = 1.0e9
poisson_ratio = 0.25
restitution = 0.9
friction = 0.0

[[particles.insert]]
source = "file"
file = "{csv_path}"
format = "csv"
material = "bpm"
radius = {C3_R}
density = {C3_RHO}
columns = {{ x = 0, y = 1, z = 2 }}

[bonds]
auto_bond = true
bond_tolerance = 1.05
bond_radius_ratio = 1.0
normal_stiffness = {C3_KN:.6e}
shear_stiffness = 0.0
twist_stiffness = 0.0
bending_stiffness = 0.0
normal_damping = {C3_GAMMA:.6e}
shear_damping = 0.0
twist_damping = 0.0
bending_damping = 0.0

[bonds.breakage]
kind = "axial_strain"
tensile = {{ kind = "constant", value = {C3_ECRIT:.6e} }}

[[group]]
name = "left_end"
region = {{ type = "block", min = [-0.01, -0.01, -0.01], max = [{left_cut:.12e}, 1.0, 1.0] }}
dynamic = true

[[group]]
name = "right_end"
region = {{ type = "block", min = [{right_cut:.12e}, -0.01, -0.01], max = [1.0, 1.0, 1.0] }}
dynamic = true

[[freeze]]
group = "left_end"

[[move_linear]]
group = "right_end"
vx = {C3_VPULL}
vy = 0.0
vz = 0.0

[output]
dir = "{dirt_out}"

[run]
dt = {C3_DT:.6e}
steps = {steps}
thermo = {max(steps, 100000)}

[benchmark]
mode = "bpm_tension"
record_every = {record_every}
bpm_length0 = {l0:.12e}
bpm_pull_vel = {C3_VPULL}
bpm_left_x_cut = {left_cut:.12e}
""")

    # 4. LAMMPS input script
    lmp_out = os.path.join(case_dir, "lmp_out")
    os.makedirs(lmp_out, exist_ok=True)
    trace_block = ""
    if record_every > 0:
        trace_file = os.path.join(lmp_out, "trace.dat")
        trace_block = f"""
variable n_b_active equal bonds
variable n_b_broken equal "{len(bonds)} - bonds"
variable strain equal "({C3_VPULL}*step*dt)/{l0:.12e}"
variable fx_pull equal f_freeze_left[1]
compute ket all ke
variable tnow equal step*dt
variable ntot equal count(all)
fix trace all print {record_every} "$(step),$(v_tnow:%.8e),$(v_ntot:%.0f),$(v_n_b_active:%.0f),$(v_n_b_broken:%.0f),$(v_strain:%.8e),$(v_fx_pull:%.8e),$(c_ket:%.8e)" file "{trace_file}" screen no title "step,t,n_atoms,n_bonds_active,n_bonds_broken,strain,force_x_pull,ke_trans"
"""
    lmp_in = os.path.join(case_dir, "in.lammps")
    with open(lmp_in, "w") as f:
        f.write(f"""units si
atom_style bpm/sphere
boundary f f f
newton on off
comm_modify vel yes
processors {px} {py} {pz}
read_data "{data_path}" extra/special/per/atom 12
special_bonds lj 0 1 1 coul 1 1 1
neighbor 0.0005 bin
neigh_modify delay 0 every {neigh_every} check yes
pair_style zero 0.0025
pair_coeff * *
bond_style bpm/spring smooth no
bond_coeff 1 {C3_KN:.6e} {C3_ECRIT:.6e} {C3_GAMMA:.6e}
region r_left block -0.01 {left_cut:.12e} -0.01 1.0 -0.01 1.0
region r_right block {right_cut:.12e} 1.0 -0.01 1.0 -0.01 1.0
group left_end region r_left
group right_end region r_right
group interior subtract all left_end right_end
velocity left_end set 0.0 0.0 0.0
fix freeze_left left_end setforce 0.0 0.0 0.0
fix pull_right right_end move linear {C3_VPULL} 0.0 0.0
fix nve interior nve/bpm/sphere
timestep {C3_DT:.6e}
thermo_style custom step atoms bonds
thermo {max(steps, 100000)}
{trace_block}
run {steps}
""")


# ── Case matrix ──────────────────────────────────────────────────────────────

def generate_all():
    os.makedirs(RUNS_DIR, exist_ok=True)
    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(PLOT_DIR, exist_ok=True)

    # Physics parity runs (1 rank, full trace)
    lx1, ly1, lz1, p1 = gen_case1_state(10, 10, 10, seed=42)
    write_case1_files(os.path.join(RUNS_DIR, "parity_granular_pour"),
                      lx1, ly1, lz1, p1, steps=15000, record_every=100,
                      px=1, py=1, pz=1, neigh_every=5)

    c2_parity = gen_case2_state(300, lz=0.04, seed=42)
    write_case2_files(os.path.join(RUNS_DIR, "parity_rotating_drum"),
                      0.04, c2_parity, steps=250000, record_every=500,
                      px=1, py=1, pz=1, neigh_every=5)

    l0_p, a3_p, b3_p = gen_case3_state(21, 6, 6)
    write_case3_files(os.path.join(RUNS_DIR, "parity_bpm_tension"),
                      21, 6, 6, l0_p, a3_p, b3_p, steps=12000, record_every=100,
                      px=1, py=1, pz=1, neigh_every=10)

    # MPI strong-scaling runs (1, 2, 4, 8 ranks, record_every=0 so zero trace I/O)
    lx1s, ly1s, lz1s, p1s = gen_case1_state(20, 20, 40, seed=101)
    c2_scale = gen_case2_state(4000, lz=0.32, seed=102)
    l0_s, a3_s, b3_s = gen_case3_state(80, 12, 12)

    for ranks in MPI_RANKS:
        px, py, pz = decomp_for("granular_pour", ranks)
        write_case1_files(os.path.join(RUNS_DIR, f"scale_granular_pour_r{ranks}"),
                          lx1s, ly1s, lz1s, p1s, steps=3000, record_every=0,
                          px=px, py=py, pz=pz, neigh_every=10)

        px, py, pz = decomp_for("rotating_drum", ranks)
        write_case2_files(os.path.join(RUNS_DIR, f"scale_rotating_drum_r{ranks}"),
                          0.32, c2_scale, steps=3000, record_every=0,
                          px=px, py=py, pz=pz, neigh_every=10)

        px, py, pz = decomp_for("bpm_tension", ranks)
        write_case3_files(os.path.join(RUNS_DIR, f"scale_bpm_tension_r{ranks}"),
                          80, 12, 12, l0_s, a3_s, b3_s, steps=4000, record_every=0,
                          px=px, py=py, pz=pz, neigh_every=10)

    print(f"Generated parity (3) + scaling ({3 * len(MPI_RANKS)}) cases in {RUNS_DIR}")


# ── Execution helpers ────────────────────────────────────────────────────────

def run_dirt(case_dir, ranks):
    cfg = os.path.join(case_dir, "config.toml")
    cmd = ["mpirun", "--oversubscribe", "-np", str(ranks), DIRT_BIN, cfg]
    t0 = time.perf_counter()
    res = subprocess.run(cmd, env=MPI_ENV, capture_output=True, text=True)
    wall_outer = time.perf_counter() - t0
    with open(os.path.join(case_dir, "dirt_run.log"), "w") as f:
        f.write(res.stdout + "\n--- STDERR ---\n" + res.stderr)
    if res.returncode != 0:
        raise RuntimeError(f"DIRT failed in {case_dir} (rc={res.returncode}):\n{res.stderr[-1000:]}")
    perf_csv = os.path.join(case_dir, "dirt_out", "perf.csv")
    with open(perf_csv) as f:
        row = next(csv.DictReader(f))
    return {
        "ranks": int(row["ranks"]),
        "n_atoms": int(float(row["n_atoms"])),
        "n_atoms_final": int(float(row["n_atoms_final"])),
        "steps": int(row["steps"]),
        "wall_s": float(row["wall_s"]),
        "atom_steps_per_s": float(row["atom_steps_per_s"]),
        "ke_final": float(row["ke_final"]),
        "wall_outer_s": wall_outer,
    }


def run_lammps(case_dir, ranks):
    lmp_in = os.path.join(case_dir, "in.lammps")
    lmp_log = os.path.join(case_dir, "lmp_out", "log.lammps")
    cmd = ["mpirun", "--oversubscribe", "-np", str(ranks), LMP_BIN, "-in", lmp_in, "-log", lmp_log]
    t0 = time.perf_counter()
    res = subprocess.run(cmd, env=MPI_ENV, capture_output=True, text=True)
    wall_outer = time.perf_counter() - t0
    with open(os.path.join(case_dir, "lmp_run.log"), "w") as f:
        f.write(res.stdout + "\n--- STDERR ---\n" + res.stderr)
    if res.returncode != 0:
        raise RuntimeError(f"LAMMPS failed in {case_dir} (rc={res.returncode}):\n{res.stdout[-1000:]}\n{res.stderr[-1000:]}")

    # Parse Loop time of <wall_s> on <P> procs for <S> steps with <N> atoms
    m = re.search(
        r"Loop time of\s+([0-9.eE+-]+)\s+on\s+(\d+)\s+procs\s+for\s+(\d+)\s+steps\s+with\s+(\d+)\s+atoms",
        res.stdout,
    )
    if not m:
        raise RuntimeError(f"Could not parse LAMMPS Loop time in {case_dir}")
    wall_s = float(m.group(1))
    procs = int(m.group(2))
    steps = int(m.group(3))
    n_atoms = int(m.group(4))
    atom_steps_per_s = (n_atoms * steps) / wall_s if wall_s > 0 else 0.0
    return {
        "ranks": procs,
        "n_atoms": n_atoms,
        "steps": steps,
        "wall_s": wall_s,
        "atom_steps_per_s": atom_steps_per_s,
        "wall_outer_s": wall_outer,
    }


def host_label():
    """The label a record gives the machine it was made on.

    `MAC_RUN_HOST` if it is set and not empty, else `<os>-<arch>`, for example
    `linux-x86_64` or `macos-arm64`; never the machine's own network name.
    """
    label = os.environ.get("MAC_RUN_HOST", "").strip()
    if label:
        return label
    system = platform.system().lower()
    return f"{'macos' if system == 'darwin' else system}-{platform.machine()}"


def run_parity():
    results = {}
    for case in ("granular_pour", "rotating_drum", "bpm_tension"):
        cdir = os.path.join(RUNS_DIR, f"parity_{case}")
        print(f"=== Running parity: {case} ===")
        d_res = run_dirt(cdir, 1)
        print(f"  DIRT  : {d_res['wall_s']:.3f}s ({d_res['atom_steps_per_s']/1e6:.3f}M atom-steps/s)")
        l_res = run_lammps(cdir, 1)
        print(f"  LAMMPS: {l_res['wall_s']:.3f}s ({l_res['atom_steps_per_s']/1e6:.3f}M atom-steps/s)")
        results[case] = {"dirt": d_res, "lammps": l_res}
    with open(os.path.join(DATA_DIR, "parity_perf.json"), "w") as f:
        json.dump({"host": host_label(), "cases": results}, f, indent=2)


def run_scaling():
    rows = []
    for case in ("granular_pour", "rotating_drum", "bpm_tension"):
        for ranks in MPI_RANKS:
            cdir = os.path.join(RUNS_DIR, f"scale_{case}_r{ranks}")
            print(f"=== Scaling: {case} (ranks={ranks}) ===")
            d_runs = [run_dirt(cdir, ranks) for _ in range(SCALING_REPS)]
            l_runs = [run_lammps(cdir, ranks) for _ in range(SCALING_REPS)]
            # Take median wall_s across reps
            d_best = sorted(d_runs, key=lambda r: r["wall_s"])[len(d_runs) // 2]
            l_best = sorted(l_runs, key=lambda r: r["wall_s"])[len(l_runs) // 2]
            ratio = d_best["atom_steps_per_s"] / l_best["atom_steps_per_s"] if l_best["atom_steps_per_s"] > 0 else 0.0
            print(
                f"  DIRT  : {d_best['wall_s']:.3f}s ({d_best['atom_steps_per_s']/1e6:.3f}M as/s) | "
                f"LAMMPS: {l_best['wall_s']:.3f}s ({l_best['atom_steps_per_s']/1e6:.3f}M as/s) | "
                f"DIRT/LMP = {ratio:.2f}x"
            )
            for code, r in (("dirt", d_best), ("lammps", l_best)):
                rows.append({
                    "case": case,
                    "code": code,
                    "ranks": ranks,
                    "n_atoms": r["n_atoms"],
                    "steps": r["steps"],
                    "wall_s": r["wall_s"],
                    "atom_steps_per_s": r["atom_steps_per_s"],
                })
    out_csv = os.path.join(DATA_DIR, "scaling_results.csv")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["case", "code", "ranks", "n_atoms", "steps", "wall_s", "atom_steps_per_s"])
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(DATA_DIR, "scaling_meta.json"), "w") as f:
        json.dump({"host": host_label(), "ranks": MPI_RANKS, "reps": SCALING_REPS}, f, indent=2)
    print(f"Wrote {out_csv}")


# ── Analysis, Pass/Fail Gates, and Plots ─────────────────────────────────────

def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def evaluate_and_plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    summary = {"host": host_label(), "cases": {}, "overall_pass": True}

    # ── Case 1: Granular Pour / Packing ──────────────────────────────────────
    c1_dir = os.path.join(RUNS_DIR, "parity_granular_pour")
    d1 = load_csv(os.path.join(c1_dir, "dirt_out", "trace.csv"))
    l1 = load_csv(os.path.join(c1_dir, "lmp_out", "trace.dat"))
    t_d1 = np.array([float(r["t"]) for r in d1])
    z_d1 = np.array([float(r["z_mean"]) for r in d1])
    ke_d1 = np.array([float(r["ke_trans"]) for r in d1])
    pe_d1 = np.array([float(r["pe_grav"]) for r in d1])

    t_l1 = np.array([float(r["t"]) for r in l1])
    z_l1 = np.array([float(r["z_mean"]) for r in l1])
    ke_l1 = np.array([float(r["ke_trans"]) for r in l1])
    pe_l1 = np.array([float(r["pe_grav"]) for r in l1])

    # Interpolate LAMMPS onto DIRT timestamps for exact trajectory RMSE
    z_l1_interp = np.interp(t_d1, t_l1, z_l1)
    z_rmse_rel = float(np.sqrt(np.mean((z_d1 - z_l1_interp) ** 2)) / z_l1[0])
    z_fin_err = float(abs(z_d1[-1] - z_l1[-1]) / abs(z_l1[-1]))
    pe_fin_err = float(abs(pe_d1[-1] - pe_l1[-1]) / abs(pe_l1[-1]))
    # Bulk packing fraction phi = N * V_p / (Lx * Ly * 2 * z_mean)
    lx1 = 10 * 0.0046
    vp1 = (4.0 / 3.0) * math.pi * C1_R**3
    phi_d1 = float((1000 * vp1) / (lx1 * lx1 * 2.0 * z_d1[-1]))
    phi_l1 = float((1000 * vp1) / (lx1 * lx1 * 2.0 * z_l1[-1]))
    phi_err = float(abs(phi_d1 - phi_l1) / phi_l1)

    c1_pass = (z_fin_err <= 0.02) and (pe_fin_err <= 0.02) and (z_rmse_rel <= 0.02)
    summary["cases"]["granular_pour"] = {
        "pass": c1_pass,
        "z_mean_final_dirt": float(z_d1[-1]),
        "z_mean_final_lammps": float(z_l1[-1]),
        "z_final_rel_err": z_fin_err,
        "pe_final_rel_err": pe_fin_err,
        "z_traj_rmse_rel": z_rmse_rel,
        "phi_dirt": phi_d1,
        "phi_lammps": phi_l1,
        "phi_rel_err": phi_err,
        "gate": "z_final <= 2%, pe_final <= 2%, z_traj_rmse <= 2%",
    }
    summary["overall_pass"] &= c1_pass

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(t_l1 * 1e3, z_l1 * 1e3, "k-", lw=2.2, label="LAMMPS (granular)")
    axes[0].plot(t_d1 * 1e3, z_d1 * 1e3, "C0--", lw=1.8, label="DIRT (hertz)")
    axes[0].set_xlabel("Time (ms)")
    axes[0].set_ylabel("Mean bed height <z> (mm)")
    axes[0].set_title(f"Case 1: Hertzian Pour/Packing (Δz_fin = {z_fin_err*100:.3f}%)")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].semilogy(t_l1 * 1e3, np.maximum(ke_l1, 1e-12), "k-", lw=2.2, label="LAMMPS KE")
    axes[1].semilogy(t_d1 * 1e3, np.maximum(ke_d1, 1e-12), "C0--", lw=1.8, label="DIRT KE")
    axes[1].set_xlabel("Time (ms)")
    axes[1].set_ylabel("Translational Kinetic Energy (J)")
    axes[1].set_title(f"Settling Dissipation (φ: {phi_d1:.4f} vs {phi_l1:.4f})")
    axes[1].legend()
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, "case1_granular_pour.png"), dpi=150)
    plt.close(fig)

    # ── Case 2: Rotating Drum with Rigid Clumps ──────────────────────────────
    c2_dir = os.path.join(RUNS_DIR, "parity_rotating_drum")
    d2 = load_csv(os.path.join(c2_dir, "dirt_out", "trace.csv"))
    l2 = load_csv(os.path.join(c2_dir, "lmp_out", "trace.dat"))
    t_d2 = np.array([float(r["t"]) for r in d2])
    ang_d2 = np.array([float(r["angle_deg"]) for r in d2])
    cx_d2 = np.array([float(r["com_x"]) for r in d2])
    cy_d2 = np.array([float(r["com_y"]) for r in d2])
    r_d2 = np.hypot(cx_d2, cy_d2)

    t_l2 = np.array([float(r["t"]) for r in l2])
    ang_l2 = np.array([float(r["angle_deg"]) for r in l2])
    cx_l2 = np.array([float(r["com_x"]) for r in l2])
    cy_l2 = np.array([float(r["com_y"]) for r in l2])
    r_l2 = np.hypot(cx_l2, cy_l2)

    # Steady window: post-avalanche cascading plateau (t >= 1.2 s of 2.5 s run)
    t_steady_start = 1.2
    m_d2 = t_d2 >= t_steady_start
    m_l2 = t_l2 >= t_steady_start
    ang_mean_d2 = float(np.mean(ang_d2[m_d2]))
    ang_mean_l2 = float(np.mean(ang_l2[m_l2]))
    ang_std_d2 = float(np.std(ang_d2[m_d2]))
    ang_std_l2 = float(np.std(ang_l2[m_l2]))
    ang_slope_d2 = float(np.polyfit(t_d2[m_d2], ang_d2[m_d2], 1)[0])
    ang_slope_l2 = float(np.polyfit(t_l2[m_l2], ang_l2[m_l2], 1)[0])
    ang_diff = abs(ang_mean_d2 - ang_mean_l2)
    r_mean_d2 = float(np.mean(r_d2[m_d2]))
    r_mean_l2 = float(np.mean(r_l2[m_l2]))
    r_diff_rel = abs(r_mean_d2 - r_mean_l2) / C2_R_DRUM

    # Verify both codes actually reached a cascading plateau (drift << Omega = 171.9 deg/s)
    plateau_ok = (abs(ang_slope_d2) <= 5.0) and (abs(ang_slope_l2) <= 5.0)
    c2_pass = plateau_ok and (ang_diff <= 3.0) and (r_diff_rel <= 0.05)
    summary["cases"]["rotating_drum"] = {
        "pass": c2_pass,
        "steady_window_s": [t_steady_start, float(t_d2[-1])],
        "angle_mean_dirt_deg": ang_mean_d2,
        "angle_mean_lammps_deg": ang_mean_l2,
        "angle_std_dirt_deg": ang_std_d2,
        "angle_std_lammps_deg": ang_std_l2,
        "angle_slope_dirt_deg_per_s": ang_slope_d2,
        "angle_slope_lammps_deg_per_s": ang_slope_l2,
        "plateau_ok": plateau_ok,
        "angle_diff_deg": ang_diff,
        "com_r_dirt": r_mean_d2,
        "com_r_lammps": r_mean_l2,
        "com_r_diff_over_Rdrum": r_diff_rel,
        "gate": "|dθ/dt| <= 5.0 deg/s (plateau), |Δangle| <= 3.0 deg, |Δr_COM|/R_drum <= 5%",
    }
    summary["overall_pass"] &= c2_pass

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(t_l2, ang_l2, "k-", lw=2.0, label="LAMMPS (rigid/small)")
    axes[0].plot(t_d2, ang_d2, "C1--", lw=1.6, label="DIRT (ClumpPlugin)")
    axes[0].axvline(t_steady_start, color="gray", ls=":", lw=1.2, label=f"Steady window (t ≥ {t_steady_start:.1f} s)")
    axes[0].hlines(ang_mean_l2, t_steady_start, t_l2[-1], colors="k", linestyles="-.", lw=1.1, alpha=0.7,
                   label=f"LAMMPS θ̄ = {ang_mean_l2:.2f}°")
    axes[0].hlines(ang_mean_d2, t_steady_start, t_d2[-1], colors="C1", linestyles=":", lw=1.4, alpha=0.9,
                   label=f"DIRT θ̄ = {ang_mean_d2:.2f}°")
    axes[0].set_xlabel("Time (s)")
    axes[0].set_ylabel("Bed COM lift angle θ (deg)")
    axes[0].set_title(f"Case 2: Rotating Drum Rigid Clumps (Δθ = {ang_diff:.2f}°)")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)

    axes[1].plot(cx_l2 * 1e3, cy_l2 * 1e3, "k-", lw=1.6, alpha=0.85, label="LAMMPS COM path")
    axes[1].plot(cx_d2 * 1e3, cy_d2 * 1e3, "C1--", lw=1.4, alpha=0.85, label="DIRT COM path")
    axes[1].set_xlabel("Bed COM x (mm)")
    axes[1].set_ylabel("Bed COM y (mm)")
    axes[1].set_title(f"COM Trajectory (Δr/R_drum = {r_diff_rel*100:.2f}%)")
    axes[1].set_aspect("equal", adjustable="datalim")
    axes[1].legend()
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, "case2_rotating_drum.png"), dpi=150)
    plt.close(fig)

    # ── Case 3: BPM Uniaxial Tension / Breakage ──────────────────────────────
    c3_dir = os.path.join(RUNS_DIR, "parity_bpm_tension")
    d3 = load_csv(os.path.join(c3_dir, "dirt_out", "trace.csv"))
    l3 = load_csv(os.path.join(c3_dir, "lmp_out", "trace.dat"))
    eps_d3 = np.array([float(r["strain"]) for r in d3])
    fx_d3 = np.array([float(r["force_x_pull"]) for r in d3])
    nb_d3 = np.array([float(r["n_bonds_broken"]) for r in d3])

    eps_l3 = np.array([float(r["strain"]) for r in l3])
    fx_l3 = np.array([float(r["force_x_pull"]) for r in l3])
    nb_l3 = np.array([float(r["n_bonds_broken"]) for r in l3])

    # Linear elastic slope fit in [0.002, 0.008]
    md = (eps_d3 >= 0.002) & (eps_d3 <= 0.008)
    ml = (eps_l3 >= 0.002) & (eps_l3 <= 0.008)
    slope_d3 = float(np.polyfit(eps_d3[md], fx_d3[md], 1)[0])
    slope_l3 = float(np.polyfit(eps_l3[ml], fx_l3[ml], 1)[0])
    slope_theory = 6 * 6 * C3_KN * C3_D0  # 36 * 1e6 * 0.002 = 72000 N
    slope_err = abs(slope_d3 - slope_l3) / abs(slope_l3)

    idx_pk_d = int(np.argmax(fx_d3))
    idx_pk_l = int(np.argmax(fx_l3))
    fpeak_d3 = float(fx_d3[idx_pk_d])
    fpeak_l3 = float(fx_l3[idx_pk_l])
    epeak_d3 = float(eps_d3[idx_pk_d])
    epeak_l3 = float(eps_l3[idx_pk_l])
    fpeak_err = abs(fpeak_d3 - fpeak_l3) / abs(fpeak_l3)
    epeak_err = abs(epeak_d3 - epeak_l3) / abs(epeak_l3)
    broken_d3 = int(nb_d3[-1])
    broken_l3 = int(nb_l3[-1])

    c3_pass = (slope_err <= 0.005) and (fpeak_err <= 0.01) and (epeak_err <= 0.01) and (broken_d3 > 0) and (broken_d3 == broken_l3)
    summary["cases"]["bpm_tension"] = {
        "pass": c3_pass,
        "slope_dirt_N": slope_d3,
        "slope_lammps_N": slope_l3,
        "slope_theory_N": slope_theory,
        "slope_rel_err": slope_err,
        "fpeak_dirt_N": fpeak_d3,
        "fpeak_lammps_N": fpeak_l3,
        "fpeak_rel_err": fpeak_err,
        "epeak_dirt": epeak_d3,
        "epeak_lammps": epeak_l3,
        "epeak_rel_err": epeak_err,
        "broken_bonds_dirt": broken_d3,
        "broken_bonds_lammps": broken_l3,
        "gate": "slope <= 0.5%, F_peak <= 1%, eps_peak <= 1%, exact broken-bond count",
    }
    summary["overall_pass"] &= c3_pass

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(eps_l3 * 100, fx_l3, "k-", lw=2.2, label="LAMMPS (bpm/spring)")
    axes[0].plot(eps_d3 * 100, fx_d3, "C2--", lw=1.8, label="DIRT (DemBondPlugin)")
    axes[0].set_xlabel("Axial engineering strain ε (%)")
    axes[0].set_ylabel("Axial tensile force F_x (N)")
    axes[0].set_title(f"Case 3: BPM Uniaxial Tension (ΔF_peak = {fpeak_err*100:.3f}%)")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].plot(eps_l3 * 100, nb_l3, "k-", lw=2.2, label=f"LAMMPS broken ({broken_l3})")
    axes[1].plot(eps_d3 * 100, nb_d3, "C2--", lw=1.8, label=f"DIRT broken ({broken_d3})")
    axes[1].set_xlabel("Axial engineering strain ε (%)")
    axes[1].set_ylabel("Cumulative broken bonds")
    axes[1].set_title(f"Brittle Fracture Progression (Δε_peak = {epeak_err*100:.3f}%)")
    axes[1].legend()
    axes[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT_DIR, "case3_bpm_tension.png"), dpi=150)
    plt.close(fig)

    # ── MPI Strong Scaling Plot (if scaling_results.csv exists) ──────────────
    scale_csv = os.path.join(DATA_DIR, "scaling_results.csv")
    if os.path.exists(scale_csv):
        srows = load_csv(scale_csv)
        cases = [("granular_pour", "Case 1: Granular Pour (16k)"),
                 ("rotating_drum", "Case 2: Rigid Clump Drum (8k)"),
                 ("bpm_tension", "Case 3: BPM Tension (11.5k)")]
        fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.2))
        scaling_summary = {}
        for col, (cname, ctitle) in enumerate(cases):
            sub_d = sorted([r for r in srows if r["case"] == cname and r["code"] == "dirt"], key=lambda r: int(r["ranks"]))
            sub_l = sorted([r for r in srows if r["case"] == cname and r["code"] == "lammps"], key=lambda r: int(r["ranks"]))
            rd = np.array([int(r["ranks"]) for r in sub_d])
            td = np.array([float(r["atom_steps_per_s"]) / 1e6 for r in sub_d])
            rl = np.array([int(r["ranks"]) for r in sub_l])
            tl = np.array([float(r["atom_steps_per_s"]) / 1e6 for r in sub_l])

            axes[0, col].plot(rl, tl, "ko-", lw=2.0, label="LAMMPS")
            axes[0, col].plot(rd, td, "C0s-", lw=2.0, label="DIRT")
            axes[0, col].set_title(ctitle)
            axes[0, col].set_xlabel("MPI ranks")
            if col == 0:
                axes[0, col].set_ylabel("Throughput (M atom-steps/s)")
            axes[0, col].set_xticks(rd)
            axes[0, col].legend()
            axes[0, col].grid(alpha=0.3)

            spd_d = td / td[0]
            spd_l = tl / tl[0]
            axes[1, col].plot(rd, rd, "k:", lw=1.2, label="Ideal linear")
            axes[1, col].plot(rl, spd_l, "ko-", lw=2.0, label="LAMMPS")
            axes[1, col].plot(rd, spd_d, "C0s-", lw=2.0, label="DIRT")
            axes[1, col].set_xlabel("MPI ranks")
            if col == 0:
                axes[1, col].set_ylabel("Strong-scaling speedup")
            axes[1, col].set_xticks(rd)
            axes[1, col].legend()
            axes[1, col].grid(alpha=0.3)

            scaling_summary[cname] = {
                "ranks": [int(x) for x in rd],
                "dirt_M_as_per_s": [round(float(x), 3) for x in td],
                "lammps_M_as_per_s": [round(float(x), 3) for x in tl],
                "dirt_speedup": [round(float(x), 2) for x in spd_d],
                "lammps_speedup": [round(float(x), 2) for x in spd_l],
            }
        fig.suptitle(f"DIRT vs LAMMPS Head-to-Head Throughput & MPI Strong Scaling ({host_label()})", fontsize=12)
        fig.tight_layout()
        fig.savefig(os.path.join(PLOT_DIR, "mpi_strong_scaling.png"), dpi=150)
        plt.close(fig)
        summary["scaling"] = scaling_summary

    out_json = os.path.join(DATA_DIR, "summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    print(f"\nOVERALL PHYSICS PARITY: {'PASS' if summary['overall_pass'] else 'FAIL'}")
    if not summary["overall_pass"]:
        sys.exit(1)


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "all"
    if cmd == "generate":
        generate_all()
    elif cmd == "parity":
        run_parity()
    elif cmd == "scaling":
        run_scaling()
    elif cmd == "graph":
        evaluate_and_plot()
    elif cmd == "all":
        generate_all()
        run_parity()
        run_scaling()
        evaluate_and_plot()
    else:
        print(f"Unknown command: {cmd}")
        sys.exit(1)


if __name__ == "__main__":
    main()
