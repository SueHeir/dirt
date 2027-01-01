#!/usr/bin/env python3
"""
bench_lpbf_recoating — 1:1 metal LPBF powder-bed recoating validation campaign
replicating Escano et al. (2018) Sci. Rep. 8:15079 and NIST PST (NIST.AMS.100-56).

Usage:
  python3 examples/bench_lpbf_recoating/sweep.py                # smoke gate
  python3 examples/bench_lpbf_recoating/sweep.py generate       # generate CSVs + TOMLs
  python3 examples/bench_lpbf_recoating/sweep.py run [cases...] # build + run cases
  python3 examples/bench_lpbf_recoating/sweep.py graph          # analyze, gate, plot
  python3 examples/bench_lpbf_recoating/sweep.py full           # full generate+run+graph
"""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
CASES_DIR = BENCH_DIR / "out"
PLOTS_DIR = BENCH_DIR / "plots"

# ---------------------------------------------------------------------------
# Primary experimental references (100% from primary sources, zero fabrication)
# ---------------------------------------------------------------------------
# Escano et al. (2018), Sci. Rep. 8:15079, DOI: 10.1038/s41598-018-33376-0
ESCANO_REF = {
    "v_blade_mm_s": 11.5,
    "mu_al": 0.25,          # Fig. 8, a = -2.5 m/s^2 on 6061 Al substrate
    "a_al_m_s2": -2.5,
    "mu_gr": 0.18,          # Fig. 8, a = -1.8 m/s^2 on high-density graphite
    "a_gr_m_s2": -1.8,
    "67um": {
        "d_mean_um": 67.0,
        "aor_mean_deg": 36.0,   # Fig. 3: 36 +/- 2 deg (range 34-37 deg)
        "aor_std_deg": 2.0,
        "ra_mean_um": 38.0,     # Fig. 4: 38 +/- 11 um
        "ra_std_um": 11.0,
        "ra_over_d": 0.57,
        "v_slope_mean_mm_s": 77.0,  # Fig. 5: 77 +/- 7 mm/s (range 70-84 mm/s)
        "v_slope_std_mm_s": 7.0,
        "v_cluster_soft_mm_s": 73.0,  # Fig. 6g: 73 +/- 23 mm/s (Cluster A)
        "v_cluster_soft_std_mm_s": 23.0,
        "v_cluster_hard_mm_s": 67.0,  # Fig. 6h: 67 +/- 15 mm/s (Cluster B)
        "v_cluster_hard_std_mm_s": 15.0,
    },
    "23um": {
        "d_mean_um": 23.0,
        "aor_mean_deg": 45.0,   # Fig. 3: 45 +/- 4 deg (range 41-48 deg)
        "aor_std_deg": 4.0,
        "ra_mean_um": 20.0,     # Fig. 4: 20 +/- 6 um
        "ra_std_um": 6.0,
        "ra_over_d": 0.87,
        "v_slope_mean_mm_s": 50.0,  # Fig. 5: 50 +/- 14 mm/s (range 36-64 mm/s)
        "v_slope_std_mm_s": 14.0,
    },
}

# NIST AMS 100-56 (Whiting et al., Nov. 2023), DOI: 10.6028/NIST.AMS.100-56
NIST_REF = {
    "d50_um": 38.4,         # Sec. 3: coarse stainless steel feedstock
    "v_blade_mm_s": 60.0,   # Sec. 3: 60 mm/s recoater velocity
    "gap_sec3_um": 40.0,    # Sec. 3: 40 um nominal gap over previous powder layer
    "gap_comp_um": 100.0,   # Sec. 4 comparison gap (2.6 * D50)
}

ALL_CASES = [
    "escano_fig8_al",
    "escano_fig8_gr",
    "escano_67um",
    "escano_23um",
    "nist_pst_40um",
    "nist_pst_100um",
]

# Loose random-sequential packing is a wedge with an 80 deg front face. After
# gravity compaction (~2.5x in z) the face is still steeper than any plausible
# repose angle, so it avalanches to the material's own repose angle during
# settling. (A vertical block released by removing the front dam instead gives
# a dam-break runout far below the repose angle; see README "Initial heap".)
HEAP_FRONT_SLOPE_DEG = 80.0

# Sensitivity-only variants of escano_67um (same packing). They show which
# uncalibrated contact parameter moves the repose angle; they are NOT gated.
SENSITIVITY_CASES = {
    "escano_67um_mur020": {"rolling_friction": 0.20, "surface_energy": 1.0e-4},
    "escano_67um_gamma1e3": {"rolling_friction": 0.05, "surface_energy": 1.0e-3},
}

SMOKE_CASES = [
    "escano_fig8_al",
    "escano_fig8_gr",
    "nist_pst_100um",
]


# ---------------------------------------------------------------------------
# Particle packing & PSD generators
# ---------------------------------------------------------------------------
def sample_psd_diameters(
    rng: np.random.Generator,
    n_target: int,
    d_mean: float,
    d_std: float,
    d_min: float,
    d_max: float,
) -> np.ndarray:
    """Sample clipped Gaussian diameters matching a target volume-weighted mean."""
    # For a Gaussian with mean mu and std sigma, volume-weighted mean is slightly
    # larger than number-weighted mean; shift number mean slightly so volume mean
    # matches Escano Fig. 1b/1c (which are plotted in volume percentage).
    mu_num = d_mean
    for _ in range(8):
        raw = rng.normal(mu_num, d_std, size=max(n_target * 2, 2000))
        clipped = raw[(raw >= d_min) & (raw <= d_max)]
        if len(clipped) < 100:
            break
        vol = clipped ** 3
        d_vol_mean = float(np.sum(clipped * vol) / np.sum(vol))
        mu_num += 0.6 * (d_mean - d_vol_mean)

    out = []
    while len(out) < n_target:
        batch = rng.normal(mu_num, d_std, size=n_target * 2)
        valid = batch[(batch >= d_min) & (batch <= d_max)]
        out.extend(valid.tolist())
    return np.array(out[:n_target], dtype=np.float64)


def pack_non_overlapping_box(
    rng: np.random.Generator,
    radii: np.ndarray,
    x_bounds: tuple[float, float],
    y_bounds: tuple[float, float],
    z_bounds: tuple[float, float],
    periodic_y: bool = False,
    max_attempts_per_particle: int = 80,
    front_slope_deg: float | None = None,
) -> list[tuple[float, float, float, float]]:
    """Fast cell-list random sequential packing with guaranteed zero overlap.

    If `front_slope_deg` is given, the packing region is a wedge: a particle is
    accepted only if its top lies under the plane z = z0 + (x1 - x) tan(theta),
    i.e. the charge has a sloped front face at the +x end instead of a vertical
    one. This lets the settled charge relax to its own repose angle instead of
    undergoing a dam-break runout when the front dam is released.
    """
    x0, x1 = x_bounds
    y0, y1 = y_bounds
    z0, z1 = z_bounds
    ly = y1 - y0
    r_max = float(np.max(radii))
    cell = 2.05 * r_max

    grid: dict[tuple[int, int, int], list[tuple[float, float, float, float]]] = defaultdict(list)
    ny_cells = max(1, int(math.floor(ly / cell))) if periodic_y else 0
    cell_y = ly / ny_cells if periodic_y else cell

    # Place largest particles first for higher packing fraction
    order = np.argsort(-radii)
    placed: list[tuple[float, float, float, float]] = []

    for idx in order:
        r = float(radii[idx])
        px_lo, px_hi = x0 + r, x1 - r
        py_lo, py_hi = (y0, y1) if periodic_y else (y0 + r, y1 - r)
        pz_lo, pz_hi = z0 + r, z1 - r
        if px_hi <= px_lo or py_hi <= py_lo or pz_hi <= pz_lo:
            continue

        for _ in range(max_attempts_per_particle):
            px = float(rng.uniform(px_lo, px_hi))
            py = float(rng.uniform(py_lo, py_hi))
            pz = float(rng.uniform(pz_lo, pz_hi))
            if front_slope_deg is not None and (pz + r - z0) > (x1 - px) * math.tan(
                math.radians(front_slope_deg)
            ):
                continue

            ix = int(math.floor((px - x0) / cell))
            iy = int(math.floor((py - y0) / cell_y)) % ny_cells if periodic_y else int(math.floor((py - y0) / cell))
            iz = int(math.floor((pz - z0) / cell))

            ok = True
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    ny_i = (iy + dy) % ny_cells if periodic_y else (iy + dy)
                    for dz in (-1, 0, 1):
                        for qx, qy, qz, qr in grid.get((ix + dx, ny_i, iz + dz), ()):
                            ddx = px - qx
                            ddy = py - qy
                            if periodic_y:
                                if ddy > 0.5 * ly:
                                    ddy -= ly
                                elif ddy < -0.5 * ly:
                                    ddy += ly
                            ddz = pz - qz
                            min_d = 1.02 * (r + qr)
                            if ddx * ddx + ddy * ddy + ddz * ddz < min_d * min_d:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if not ok:
                    break

            if ok:
                rec = (px, py, pz, r)
                grid[(ix, iy, iz)].append(rec)
                placed.append(rec)
                break

    return placed


def write_particles_csv(path: Path, particles: list[tuple[float, float, float, float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        for x, y, z, r in particles:
            w.writerow([f"{x:.9e}", f"{y:.9e}", f"{z:.9e}", f"{r:.9e}"])


# ---------------------------------------------------------------------------
# Case generators
# ---------------------------------------------------------------------------
def generate_fig8_case(case_name: str, wall_mat: str, wall_mu_param: float) -> None:
    """Escano et al. (2018) Fig. 8 single-particle boundary friction check."""
    cdir = CASES_DIR / case_name
    (cdir / "data").mkdir(parents=True, exist_ok=True)
    # Single 67 um 316L sphere seated on substrate (z = r) with initial vx = 0.08 m/s
    r = 3.35e-5
    csv_path = cdir / "data" / "particles.csv"
    write_particles_csv(csv_path, [(0.0005, 0.0005, r, r)])

    rel_csv = csv_path.relative_to(REPO_ROOT)
    rel_out = cdir.relative_to(REPO_ROOT)

    toml_text = f"""# {case_name} — Escano et al. (2018) Fig. 8 boundary friction verification
wall_model_fallback = true

[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.0050
y_low = 0.0
y_high = 0.0010
z_low = 0.0
z_high = 0.0010
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.3
bin_size = 0.0002

[gravity]
gz = -9.81

[dem]
contact_model = "hertz"
adhesion_model = "jkr_full"
rolling_model = "type_c"

[[dem.materials]]
name = "steel316L"
youngs_mod = 1.0e7
poisson_ratio = 0.30
restitution = 0.50
friction = 0.50
rolling_friction = 0.0
rolling_damping = 0.0
surface_energy = 1.0e-4

[[dem.materials]]
name = "{wall_mat}"
youngs_mod = 1.0e7
poisson_ratio = 0.30
restitution = 0.50
friction = {wall_mu_param:.6f}
rolling_friction = 0.0
rolling_damping = 0.0
surface_energy = 0.0

[[particles.insert]]
source = "file"
file = "{rel_csv}"
format = "csv"
material = "steel316L"
radius = {r:.6e}
density = 7990.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "{wall_mat}"
name = "substrate"

[lpbf_recoating]
blade_x_start = 0.0001
blade_speed = 0.0
gap_height = 0.0005
blade_thickness = 0.0001
edge_radius = 0.00001
z_substrate = 0.0
n_fixed_bed = 0
d_mean = 6.7e-5
sample_interval = 200
snapshot_stride = 1
settle_damper_gamma = 0.0
settle_damper_steps = 0
initial_vx = 0.08

[output]
dir = "{rel_out}"

[[run]]
name = "settling"
steps = 100
thermo = 100
dt = 5.0e-7

[[run]]
name = "spreading"
steps = 12000
thermo = 4000
dt = 5.0e-7
"""
    (cdir / "config.toml").write_text(toml_text)


def generate_escano_67um(
    case_name: str = "escano_67um",
    rolling_friction: float = 0.05,
    surface_energy: float = 1.0e-4,
) -> None:
    """1:1 full-width (1.0 mm graphite channel) Escano et al. (2018) 67 um 316L.

    `rolling_friction` / `surface_energy` overrides exist only for the
    SENSITIVITY_CASES (same packing seed); they are not used by any gate.
    """
    cdir = CASES_DIR / case_name
    (cdir / "data").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2018067)

    # Escano Fig. 1b: volume-weighted mean 67 um, range ~30-110 um
    radii = 0.5 * sample_psd_diameters(rng, 4500, 67e-6, 18e-6, 30e-6, 110e-6)
    particles = pack_non_overlapping_box(
        rng,
        radii,
        x_bounds=(0.00062, 0.00225),
        y_bounds=(0.0, 0.0010),
        z_bounds=(0.0, 0.0022),
        periodic_y=False,
        front_slope_deg=HEAP_FRONT_SLOPE_DEG,
    )
    csv_path = cdir / "data" / "particles.csv"
    write_particles_csv(csv_path, particles)
    # Also write the default config's particle file so `cargo run --example bench_lpbf_recoating` works
    if case_name == "escano_67um":
        write_particles_csv(BENCH_DIR / "data" / "particles_escano67.csv", particles)

    d_arr = np.array([2.0 * p[3] for p in particles])
    d_vol = float(np.sum(d_arr ** 4) / np.sum(d_arr ** 3)) * 1e6
    print(f"  [gen] escano_67um: N={len(particles)}, d_vol_mean={d_vol:.1f} um, d_num_mean={d_arr.mean()*1e6:.1f} um")

    rel_csv = csv_path.relative_to(REPO_ROOT)
    rel_out = cdir.relative_to(REPO_ROOT)

    toml_text = f"""# {case_name} — 1:1 Escano et al. (2018) 67 um 316L (1.0 mm graphite channel, 11.5 mm/s)
wall_model_fallback = true

[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.0070
y_low = 0.0
y_high = 0.0010
z_low = 0.0
z_high = 0.0026
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.3
bin_size = 0.00018

[gravity]
gz = -9.81

[dem]
contact_model = "hertz"
adhesion_model = "jkr_full"
rolling_model = "type_c"

[[dem.materials]]
name = "steel316L"
youngs_mod = 1.0e7
poisson_ratio = 0.30
restitution = 0.50
friction = 0.50
rolling_friction = {rolling_friction}
rolling_damping = 0.30
surface_energy = {surface_energy:.3e}

[[dem.materials]]
name = "aluminum"
youngs_mod = 1.0e7
poisson_ratio = 0.33
restitution = 0.50
friction = 0.125
rolling_friction = 0.02
rolling_damping = 0.30
surface_energy = 0.0

[[dem.materials]]
name = "graphite"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.50
friction = 0.0648
rolling_friction = 0.02
rolling_damping = 0.30
surface_energy = 0.0

[[particles.insert]]
source = "file"
file = "{rel_csv}"
format = "csv"
material = "steel316L"
radius = 3.35e-5
density = 7990.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "aluminum"
name = "substrate"

[[wall]]
point_y = 0.0
normal_y = 1.0
material = "graphite"
name = "wall_ymin"

[[wall]]
point_y = 0.0010
normal_y = -1.0
material = "graphite"
name = "wall_ymax"

[[wall]]
point_x = 0.0
normal_x = 1.0
material = "graphite"
name = "wall_xmin"

[[wall]]
point_x = 0.0070
normal_x = -1.0
material = "graphite"
name = "wall_xmax"

[[wall]]
point_x = 0.0069
normal_x = -1.0
material = "graphite"
name = "front_dam"

[[wall]]
point_x = 0.0006
normal_x = 1.0
material = "aluminum"
name = "blade_front"
bound_x_low = 0.0006
bound_x_high = 0.0009
bound_z_low = 0.00015

[[wall]]
point_z = 0.00012
normal_z = -1.0
material = "aluminum"
name = "blade_bottom"
bound_x_low = 0.0002
bound_x_high = 0.00057
bound_z_high = 0.00012

[[wall]]
type = "cylinder"
axis = "y"
center = [0.00057, 0.00015]
radius = 0.00003
inside = false
material = "aluminum"
name = "blade_edge"

[lpbf_recoating]
blade_x_start = 0.0006
blade_speed = 0.0115
gap_height = 0.00012
blade_thickness = 0.0004
edge_radius = 0.00003
z_substrate = 0.0
n_fixed_bed = 0
d_mean = 6.7e-5
sample_interval = 1000
snapshot_stride = 5
settle_damper_gamma = 120.0
settle_damper_steps = 100000

[output]
dir = "{rel_out}"

[[run]]
name = "settling"
steps = 160000
thermo = 10000
dt = 5.0e-7

[[run]]
name = "spreading"
steps = 400000
thermo = 40000
dt = 5.0e-7
"""
    (cdir / "config.toml").write_text(toml_text)


def generate_escano_23um() -> None:
    """Escano et al. (2018) 23 um 316L (periodic y-slice W_y = 0.22 mm = 9.6 d, 11.5 mm/s)."""
    cdir = CASES_DIR / "escano_23um"
    (cdir / "data").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2018023)

    # Escano Fig. 1c: volume-weighted mean 23 um, range ~12-38 um
    radii = 0.5 * sample_psd_diameters(rng, 5500, 23e-6, 5.5e-6, 12e-6, 38e-6)
    particles = pack_non_overlapping_box(
        rng,
        radii,
        x_bounds=(0.00042, 0.00135),
        y_bounds=(0.0, 0.00022),
        z_bounds=(0.0, 0.00095),
        periodic_y=True,
        front_slope_deg=HEAP_FRONT_SLOPE_DEG,
    )
    csv_path = cdir / "data" / "particles.csv"
    write_particles_csv(csv_path, particles)

    d_arr = np.array([2.0 * p[3] for p in particles])
    d_vol = float(np.sum(d_arr ** 4) / np.sum(d_arr ** 3)) * 1e6
    print(f"  [gen] escano_23um: N={len(particles)}, d_vol_mean={d_vol:.1f} um, d_num_mean={d_arr.mean()*1e6:.1f} um")

    rel_csv = csv_path.relative_to(REPO_ROOT)
    rel_out = cdir.relative_to(REPO_ROOT)

    # Same physical material parameters as escano_67um (E=1e7 Pa, gamma=1e-4 J/m^2,
    # mu_pp=0.50, mu_Al=0.25) — the 8.5x higher Bond number at 23 um is emergent!
    toml_text = f"""# escano_23um — Escano et al. (2018) 23 um 316L (periodic y-slice 0.22 mm, 11.5 mm/s)
wall_model_fallback = true

[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = 0.0045
y_low = 0.0
y_high = 0.00022
z_low = 0.0
z_high = 0.0012
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.3
bin_size = 0.00006

[gravity]
gz = -9.81

[dem]
contact_model = "hertz"
adhesion_model = "jkr_full"
rolling_model = "type_c"

[[dem.materials]]
name = "steel316L"
youngs_mod = 1.0e7
poisson_ratio = 0.30
restitution = 0.50
friction = 0.50
rolling_friction = 0.05
rolling_damping = 0.30
surface_energy = 1.0e-4

[[dem.materials]]
name = "aluminum"
youngs_mod = 1.0e7
poisson_ratio = 0.33
restitution = 0.50
friction = 0.125
rolling_friction = 0.02
rolling_damping = 0.30
surface_energy = 0.0

[[dem.materials]]
name = "graphite"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.50
friction = 0.0648
rolling_friction = 0.02
rolling_damping = 0.30
surface_energy = 0.0

[[particles.insert]]
source = "file"
file = "{rel_csv}"
format = "csv"
material = "steel316L"
radius = 1.15e-5
density = 7990.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "aluminum"
name = "substrate"

[[wall]]
point_x = 0.0
normal_x = 1.0
material = "graphite"
name = "wall_xmin"

[[wall]]
point_x = 0.0045
normal_x = -1.0
material = "graphite"
name = "wall_xmax"

[[wall]]
point_x = 0.0044
normal_x = -1.0
material = "graphite"
name = "front_dam"

[[wall]]
point_x = 0.0004
normal_x = 1.0
material = "aluminum"
name = "blade_front"
bound_x_low = 0.0004
bound_x_high = 0.0006
bound_z_low = 0.000095

[[wall]]
point_z = 0.00008
normal_z = -1.0
material = "aluminum"
name = "blade_bottom"
bound_x_low = 0.0001
bound_x_high = 0.000385
bound_z_high = 0.00008

[[wall]]
type = "cylinder"
axis = "y"
center = [0.000385, 0.000095]
radius = 0.000015
inside = false
material = "aluminum"
name = "blade_edge"

[lpbf_recoating]
blade_x_start = 0.0004
blade_speed = 0.0115
gap_height = 0.00008
blade_thickness = 0.0003
edge_radius = 0.000015
z_substrate = 0.0
n_fixed_bed = 0
d_mean = 2.3e-5
sample_interval = 2000
snapshot_stride = 5
settle_damper_gamma = 200.0
settle_damper_steps = 200000

[output]
dir = "{rel_out}"

[[run]]
name = "settling"
steps = 300000
thermo = 15000
dt = 2.0e-7

[[run]]
name = "spreading"
steps = 600000
thermo = 60000
dt = 2.0e-7
"""
    (cdir / "config.toml").write_text(toml_text)


def generate_nist_pst_case(case_name: str, gap_um: float, use_rough_bed: bool) -> None:
    """NIST AMS 100-56 Sec. 3/4: D50 = 38.4 um stainless steel at v_blade = 60 mm/s."""
    cdir = CASES_DIR / case_name
    (cdir / "data").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2023000 + int(gap_um))

    wy = 0.00040  # 0.40 mm periodic slice (~10.4 * D50)
    x_hi = 0.0060
    particles: list[tuple[float, float, float, float]] = []

    n_fixed = 0
    z_sub = 0.0
    if use_rough_bed:
        # Single rough monolayer of pinned previously-spread powder (NIST Sec. 3)
        r_bed = 1.92e-5
        dx_bed = 2.08 * r_bed
        dy_bed = wy / max(1, int(round(wy / (2.08 * r_bed))))
        nx_bed = int(math.floor((x_hi - 0.0002) / dx_bed))
        ny_bed = int(round(wy / dy_bed))
        for ix in range(nx_bed):
            for iy in range(ny_bed):
                px = 0.0001 + (ix + 0.5) * dx_bed
                py = (iy + 0.5) * dy_bed
                # Slight vertical jitter (+/- 2 um) to mimic rough previous layer
                pz = r_bed + float(rng.uniform(-2e-6, 2e-6))
                particles.append((px, py, pz, r_bed))
        n_fixed = len(particles)
        z_sub = 2.0 * r_bed  # nominal top of previous spread layer

    # Free feedstock powder: D50 = 38.4 um (range 20-56 um)
    radii_free = 0.5 * sample_psd_diameters(rng, 4200, 38.4e-6, 8.5e-6, 20e-6, 56e-6)
    free_pts = pack_non_overlapping_box(
        rng,
        radii_free,
        x_bounds=(0.00062, 0.00190),
        y_bounds=(0.0, wy),
        z_bounds=(z_sub + 5e-6, z_sub + 0.00155),
        periodic_y=True,
        front_slope_deg=HEAP_FRONT_SLOPE_DEG,
    )
    particles.extend(free_pts)

    csv_path = cdir / "data" / "particles.csv"
    write_particles_csv(csv_path, particles)

    d_free = np.array([2.0 * p[3] for p in free_pts])
    d50_vol = float(np.median(d_free)) * 1e6
    d_vol = float(np.sum(d_free ** 4) / np.sum(d_free ** 3)) * 1e6
    print(
        f"  [gen] {case_name}: N_fixed={n_fixed}, N_free={len(free_pts)}, "
        f"d_vol_mean={d_vol:.1f} um, d50_num={d50_vol:.1f} um, gap={gap_um:.0f} um"
    )

    rel_csv = csv_path.relative_to(REPO_ROOT)
    rel_out = cdir.relative_to(REPO_ROOT)
    gap_m = gap_um * 1e-6
    r_edge = 1.5e-5
    z_gap = z_sub + gap_m

    toml_text = f"""# {case_name} — NIST PST (NIST.AMS.100-56): D50=38.4 um, v_blade=60 mm/s, gap={gap_um:.0f} um
wall_model_fallback = true

[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = {x_hi:.5f}
y_low = 0.0
y_high = {wy:.5f}
z_low = 0.0
z_high = 0.0020
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.3
bin_size = 0.00009

[gravity]
gz = -9.81

[dem]
contact_model = "hertz"
adhesion_model = "jkr_full"
rolling_model = "type_c"

[[dem.materials]]
name = "steel316L"
youngs_mod = 1.0e7
poisson_ratio = 0.30
restitution = 0.50
friction = 0.50
rolling_friction = 0.05
rolling_damping = 0.30
surface_energy = 1.0e-4

[[dem.materials]]
name = "blade_ceramic"
youngs_mod = 1.0e7
poisson_ratio = 0.25
restitution = 0.50
friction = 0.125
rolling_friction = 0.02
rolling_damping = 0.30
surface_energy = 0.0

[[particles.insert]]
source = "file"
file = "{rel_csv}"
format = "csv"
material = "steel316L"
radius = 1.92e-5
density = 7990.0
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "steel316L"
name = "substrate"

[[wall]]
point_x = 0.0
normal_x = 1.0
material = "blade_ceramic"
name = "wall_xmin"

[[wall]]
point_x = {x_hi:.5f}
normal_x = -1.0
material = "blade_ceramic"
name = "wall_xmax"

[[wall]]
point_x = 0.00590
normal_x = -1.0
material = "blade_ceramic"
name = "front_dam"

[[wall]]
point_x = 0.0006
normal_x = 1.0
material = "blade_ceramic"
name = "blade_front"
bound_x_low = 0.0006
bound_x_high = 0.00085
bound_z_low = {z_gap + r_edge:.7f}

[[wall]]
point_z = {z_gap:.7f}
normal_z = -1.0
material = "blade_ceramic"
name = "blade_bottom"
bound_x_low = 0.0002
bound_x_high = {0.0006 - r_edge:.7f}
bound_z_high = {z_gap:.7f}

[[wall]]
type = "cylinder"
axis = "y"
center = [{0.0006 - r_edge:.7f}, {z_gap + r_edge:.7f}]
radius = {r_edge:.7f}
inside = false
material = "blade_ceramic"
name = "blade_edge"

[lpbf_recoating]
blade_x_start = 0.0006
blade_speed = 0.060
gap_height = {gap_m:.7f}
blade_thickness = 0.0004
edge_radius = {r_edge:.7f}
z_substrate = {z_sub:.7f}
n_fixed_bed = {n_fixed}
d_mean = 3.84e-5
sample_interval = 1000
snapshot_stride = 4
settle_damper_gamma = 160.0
settle_damper_steps = 130000

[output]
dir = "{rel_out}"

[[run]]
name = "settling"
steps = 200000
thermo = 12500
dt = 3.5e-7

[[run]]
name = "spreading"
steps = 140000
thermo = 20000
dt = 3.5e-7
"""
    (cdir / "config.toml").write_text(toml_text)


def generate_all(cases: list[str]) -> None:
    print("Generating LPBF recoating benchmark cases...")
    if "escano_fig8_al" in cases:
        generate_fig8_case("escano_fig8_al", "aluminum", 0.125)
    if "escano_fig8_gr" in cases:
        generate_fig8_case("escano_fig8_gr", "graphite", 0.0648)
    if "escano_67um" in cases:
        generate_escano_67um()
    for name, kw in SENSITIVITY_CASES.items():
        if name in cases:
            generate_escano_67um(name, **kw)
    if "escano_23um" in cases:
        generate_escano_23um()
    if "nist_pst_40um" in cases:
        generate_nist_pst_case("nist_pst_40um", 40.0, use_rough_bed=True)
    if "nist_pst_100um" in cases:
        generate_nist_pst_case("nist_pst_100um", 100.0, use_rough_bed=False)


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------
def build_binary() -> Path:
    cmd = [
        "cargo",
        "build",
        "--release",
        "--example",
        "bench_lpbf_recoating",
        "--no-default-features",
        "--features",
        "precision-double",
    ]
    print("Building:", " ".join(cmd))
    subprocess.run(cmd, cwd=REPO_ROOT, check=True)
    return REPO_ROOT / "target" / "release" / "examples" / "bench_lpbf_recoating"


def run_cases(cases: list[str], no_build: bool = False) -> None:
    bin_path = REPO_ROOT / "target" / "release" / "examples" / "bench_lpbf_recoating"
    if not no_build or not bin_path.exists():
        bin_path = build_binary()

    for c in cases:
        cfg = CASES_DIR / c / "config.toml"
        if not cfg.exists():
            generate_all([c])
        t0 = time.time()
        print(f"\n=== Running {c} ===")
        subprocess.run([str(bin_path), str(cfg)], cwd=REPO_ROOT, check=True)
        print(f"=== Finished {c} in {time.time() - t0:.1f}s ===")


# ---------------------------------------------------------------------------
# Analysis utilities
# ---------------------------------------------------------------------------
def load_snapshots(case_name: str) -> dict[int, dict[str, Any]]:
    snap_path = CASES_DIR / case_name / "data" / "snapshots.csv"
    if not snap_path.exists():
        return {}
    snaps: dict[int, dict[str, Any]] = {}
    with snap_path.open("r", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            sid = int(row["snap_id"])
            if sid not in snaps:
                snaps[sid] = {
                    "time": float(row["time"]),
                    "blade_x": float(row["blade_x"]),
                    "tag": [],
                    "x": [],
                    "y": [],
                    "z": [],
                    "vx": [],
                    "vy": [],
                    "vz": [],
                    "r": [],
                }
            s = snaps[sid]
            s["tag"].append(int(row["tag"]))
            s["x"].append(float(row["x"]))
            s["y"].append(float(row["y"]))
            s["z"].append(float(row["z"]))
            s["vx"].append(float(row["vx"]))
            s["vy"].append(float(row["vy"]))
            s["vz"].append(float(row["vz"]))
            s["r"].append(float(row["r"]))
    for s in snaps.values():
        for k in ("tag", "x", "y", "z", "vx", "vy", "vz", "r"):
            s[k] = np.array(s[k])
    return snaps


def spread_start_ke(case_name: str) -> float:
    """Total kinetic energy (J) at the instant the blade starts moving.

    A settled heap should be orders of magnitude below the in-flow KE; this
    is reported so a reader can check the heap was at rest before spreading.
    """
    p = CASES_DIR / case_name / "data" / "recoating_trace.csv"
    if not p.exists():
        return float("nan")
    with p.open() as f:
        rows = list(csv.DictReader(f))
    return float(rows[0]["ke"]) if rows else float("nan")


def analyze_fig8_case(case_name: str) -> dict[str, float]:
    snaps = load_snapshots(case_name)
    if not snaps:
        return {}
    times = []
    vxs = []
    for sid in sorted(snaps):
        s = snaps[sid]
        if len(s["vx"]) == 0:
            continue
        vx = float(s["vx"][0])
        if vx > 0.005:
            times.append(s["time"])
            vxs.append(vx)
    if len(times) < 4:
        return {}
    t_arr = np.array(times)
    v_arr = np.array(vxs)
    # Use initial sliding segment (before slip->roll transition t* = 2*v0/(7*mu*g))
    # For v0=0.08, mu=0.25 -> t* = 9.3 ms; mu=0.18 -> t* = 12.9 ms.
    # Fit on t <= 0.004 s (pure gross sliding!).
    mask = t_arr <= 0.004
    if np.sum(mask) < 3:
        mask = np.arange(len(t_arr)) < min(len(t_arr), 6)
    slope, _ = np.polyfit(t_arr[mask], v_arr[mask], 1)
    mu_meas = -slope / 9.81
    return {"accel_m_s2": float(slope), "mu_measured": float(mu_meas)}


def analyze_escano_heap(
    case_name: str,
    d_mean: float,
    gap_height: float,
    t_steady_min: float,
    t_steady_max: float,
    v_blade: float = 0.0115,
) -> dict[str, Any]:
    """Compute Escano et al. (2018) dynamic AoR, Ra, slope speed, and cluster/wavefront speed."""
    snaps = load_snapshots(case_name)
    if not snaps:
        return {}

    aor_times: list[float] = []
    aor_vals: list[float] = []
    ra_vals: list[float] = []
    slope_speeds_snap: list[float] = []
    cluster_speeds_snap: list[float] = []
    comoving_frac: list[float] = []
    median_vx_ratio: list[float] = []
    rep_snap: dict[str, Any] | None = None

    bin_w = 1.4 * d_mean

    for sid in sorted(snaps):
        s = snaps[sid]
        t = s["time"]
        if t < t_steady_min or t > t_steady_max:
            continue

        xb = s["blade_x"]
        x = s["x"]
        z = s["z"]
        r = s["r"]
        vx = s["vx"]
        vz = s["vz"]

        # Particles in front of the blade
        front = x > xb + 0.5 * d_mean
        if np.sum(front) < 50:
            continue

        xf = x[front]
        zf = z[front]
        rf = r[front]
        vxf = vx[front]
        vzf = vz[front]
        # "Sled" diagnostic: how much of the charge simply rides with the blade.
        comoving_frac.append(float(np.mean(vxf > 0.5 * v_blade)))
        median_vx_ratio.append(float(np.median(vxf) / v_blade))

        # Upper free surface profile z_surf(x) binned in x
        x_rel = xf - xb
        x_max_rel = float(np.percentile(x_rel, 99.5))
        n_bins = max(8, int(math.ceil(x_max_rel / bin_w)))
        bx_list = []
        bz_list = []
        for b in range(n_bins):
            lo = b * bin_w
            hi = (b + 1) * bin_w
            m = (x_rel >= lo) & (x_rel < hi)
            if np.sum(m) >= 2:
                bx_list.append(xb + 0.5 * (lo + hi))
                bz_list.append(float(np.max(zf[m] + rf[m])))

        if len(bx_list) < 6:
            continue
        bx = np.array(bx_list)
        bz = np.array(bz_list)

        # Locate heap crest (max height near blade) and toe
        crest_idx = int(np.argmax(bz))
        h_max = float(bz[crest_idx])
        if h_max < gap_height + 4.0 * d_mean:
            continue

        # Active slope region: to the right of crest, height between 15% and 88% of crest height
        bx_r = bx[crest_idx:]
        bz_r = bz[crest_idx:]
        # Trim after first bin that drops to near substrate (toe)
        toe_candidates = np.where(bz_r < max(1.5 * d_mean, 0.12 * h_max))[0]
        if len(toe_candidates) > 0 and toe_candidates[0] >= 4:
            bx_r = bx_r[: toe_candidates[0]]
            bz_r = bz_r[: toe_candidates[0]]

        slope_mask = (bz_r >= 0.15 * h_max) & (bz_r <= 0.88 * h_max)
        if np.sum(slope_mask) < 4:
            continue

        xs = bx_r[slope_mask]
        zs = bz_r[slope_mask]
        m_slope, b_int = np.polyfit(xs, zs, 1)
        if m_slope >= -0.05:
            continue

        alpha_rad = math.atan(-m_slope)
        alpha_deg = math.degrees(alpha_rad)
        aor_times.append(t)
        aor_vals.append(alpha_deg)

        # Arithmetic average perpendicular roughness Ra (Escano Fig. 4)
        z_fit = m_slope * xs + b_int
        perp_dev = np.abs(zs - z_fit) * math.cos(alpha_rad)
        ra_vals.append(float(np.mean(perp_dev)))

        # Slope surface flow speed (Escano Fig. 5): particles within 1.5*d_mean of
        # the fitted slope surface in [xs.min(), xs.max()] moving downslope
        z_line_all = m_slope * xf + b_int
        perp_dist = np.abs(zf - z_line_all) * math.cos(alpha_rad)
        on_slope = (
            (xf >= xs[0])
            & (xf <= xs[-1])
            & (perp_dist <= 1.5 * d_mean)
            & (vxf > 0.005)
            & (vzf < -0.002)
        )
        if np.sum(on_slope) >= 3:
            sp = np.hypot(vxf[on_slope], vzf[on_slope]) * 1e3  # mm/s
            # Track top-moving surface avalanching particles (Escano tracked 8 surface particles)
            k_track = min(len(sp), 12)
            top_sp = np.sort(sp)[-k_track:]
            slope_speeds_snap.append(float(np.mean(top_sp)))

            # Cluster / wavefront speed: connected components of contacting surface particles
            # (or local neighborhood averages of size >= 3 on the slope)
            sx = xf[on_slope]
            sy = s["y"][front][on_slope]
            sz = zf[on_slope]
            sr = rf[on_slope]
            svx = vxf[on_slope]
            svz = vzf[on_slope]
            n_s = len(sx)
            visited = np.zeros(n_s, dtype=bool)
            for i in range(n_s):
                if visited[i]:
                    continue
                comp = [i]
                visited[i] = True
                head = 0
                while head < len(comp):
                    u = comp[head]
                    head += 1
                    dx = sx - sx[u]
                    dy = sy - sy[u]
                    dz = sz - sz[u]
                    dist = np.sqrt(dx * dx + dy * dy + dz * dz)
                    nbrs = np.where((~visited) & (dist <= 1.25 * (sr + sr[u])))[0]
                    for v in nbrs:
                        visited[v] = True
                        comp.append(int(v))
                if len(comp) >= 3:
                    cvx = float(np.mean(svx[comp]))
                    cvz = float(np.mean(svz[comp]))
                    cluster_speeds_snap.append(math.hypot(cvx, cvz) * 1e3)

        if rep_snap is None and t >= 0.5 * (t_steady_min + t_steady_max):
            rep_snap = {
                "time": t,
                "blade_x": xb,
                "x": x,
                "z": z,
                "r": r,
                "slope_x": xs,
                "slope_z_fit": z_fit,
                "alpha_deg": alpha_deg,
                "gap_height": gap_height,
            }

    if not aor_vals:
        return {}

    return {
        "n_snaps": len(aor_vals),
        "times_s": aor_times,
        "aor_deg_series": aor_vals,
        "aor_mean_deg": float(np.mean(aor_vals)),
        "aor_std_deg": float(np.std(aor_vals)),
        "ra_mean_um": float(np.mean(ra_vals) * 1e6),
        "ra_std_um": float(np.std(ra_vals) * 1e6),
        "ra_over_d": float(np.mean(ra_vals) / d_mean),
        "v_slope_mean_mm_s": float(np.mean(slope_speeds_snap)) if slope_speeds_snap else float("nan"),
        "v_slope_std_mm_s": float(np.std(slope_speeds_snap)) if slope_speeds_snap else float("nan"),
        "v_slope_series_mm_s": slope_speeds_snap,
        "v_cluster_mean_mm_s": float(np.mean(cluster_speeds_snap)) if cluster_speeds_snap else float("nan"),
        "v_cluster_std_mm_s": float(np.std(cluster_speeds_snap)) if cluster_speeds_snap else float("nan"),
        "n_clusters": len(cluster_speeds_snap),
        "frac_front_moving_gt_half_vblade": float(np.mean(comoving_frac)) if comoving_frac else float("nan"),
        "median_vx_over_vblade_front": float(np.mean(median_vx_ratio)) if median_vx_ratio else float("nan"),
        "rep_snap": rep_snap,
    }


def analyze_nist_pst(
    case_name: str,
    gap_m: float,
    z_sub: float,
    wy: float,
    v_blade: float,
) -> dict[str, Any]:
    """Compute NIST AMS 100-56 Sec. 3 PIV velocity fields & Sec. 4 spread-layer metrics."""
    snaps = load_snapshots(case_name)
    if not snaps:
        return {}

    sids = sorted(snaps)
    # Composite PIV-like 2D velocity field in blade-centered coordinates (x_rel = x - blade_x, z_rel = z - z_sub)
    # mirroring NIST AMS 100-56 Figs. 10 (lab frame) and 11 (blade frame).
    x_edges = np.linspace(-0.0005, 0.0014, 24)
    z_edges = np.linspace(0.0, 0.0009, 14)
    nx, nz = len(x_edges) - 1, len(z_edges) - 1
    sum_vx = np.zeros((nz, nx))
    sum_vz = np.zeros((nz, nx))
    cnt = np.zeros((nz, nx))

    mid_snaps = [snaps[sid] for sid in sids if 0.012 <= snaps[sid]["time"] <= 0.042]
    for s in mid_snaps:
        xr = s["x"] - s["blade_x"]
        zr = s["z"] - z_sub
        ix = np.searchsorted(x_edges, xr) - 1
        iz = np.searchsorted(z_edges, zr) - 1
        valid = (ix >= 0) & (ix < nx) & (iz >= 0) & (iz < nz)
        for i in np.where(valid)[0]:
            sum_vx[iz[i], ix[i]] += s["vx"][i]
            sum_vz[iz[i], ix[i]] += s["vz"][i]
            cnt[iz[i], ix[i]] += 1.0

    with np.errstate(invalid="ignore", divide="ignore"):
        vx_lab = np.where(cnt >= 3, sum_vx / cnt, np.nan)
        vz_lab = np.where(cnt >= 3, sum_vz / cnt, np.nan)
        vx_rel = vx_lab - v_blade
        vz_rel = vz_lab

    # Spread-layer characterization from the final snapshot behind the blade (NIST Sec. 4)
    last = snaps[sids[-1]]
    xb_end = last["blade_x"]
    # Steady spread window: [x_start + 0.4 mm, xb_end - 0.5 mm]
    x_win_lo = 0.0009
    x_win_hi = max(x_win_lo + 0.0004, xb_end - 0.0005)
    in_layer = (last["x"] >= x_win_lo) & (last["x"] <= x_win_hi) & (last["z"] >= z_sub)

    n_layer = int(np.sum(in_layer))
    vol_solid = float(np.sum((4.0 / 3.0) * math.pi * (last["r"][in_layer] ** 3)))
    vol_nom = (x_win_hi - x_win_lo) * wy * gap_m
    phi_layer = vol_solid / vol_nom if vol_nom > 0 else 0.0

    d_feed = 2.0 * last["r"] * 1e6
    d_layer = 2.0 * last["r"][in_layer] * 1e6 if n_layer > 0 else np.array([0.0])
    z_top_layer = (last["z"][in_layer] + last["r"][in_layer] - z_sub) * 1e6 if n_layer > 0 else np.array([0.0])

    # Flow speed in the shear/slope zone in front of the blade (lab frame)
    speed_lab_mm_s = np.hypot(vx_lab, vz_lab) * 1e3
    max_lab_speed = float(np.nanmax(speed_lab_mm_s)) if np.any(np.isfinite(speed_lab_mm_s)) else 0.0
    max_loc = None
    if np.any(np.isfinite(speed_lab_mm_s)):
        iz_m, ix_m = np.unravel_index(int(np.nanargmax(speed_lab_mm_s)), speed_lab_mm_s.shape)
        max_loc = [
            float(0.5 * (x_edges[ix_m] + x_edges[ix_m + 1]) * 1e3),
            float(0.5 * (z_edges[iz_m] + z_edges[iz_m + 1]) * 1e3),
        ]

    return {
        "n_mid_snaps": len(mid_snaps),
        "blade_x_end_mm": xb_end * 1e3,
        "n_layer_particles": n_layer,
        "phi_layer": float(phi_layer),
        "d50_feed_um": float(np.median(d_feed)),
        "d50_layer_um": float(np.median(d_layer)),
        "d90_feed_um": float(np.percentile(d_feed, 90)),
        "d90_layer_um": float(np.percentile(d_layer, 90)) if n_layer > 0 else 0.0,
        "mean_top_height_um": float(np.mean(z_top_layer)),
        "p90_top_height_um": float(np.percentile(z_top_layer, 90)) if n_layer > 0 else 0.0,
        "max_lab_speed_mm_s": max_lab_speed,
        "max_lab_speed_loc_mm": max_loc,
        "x_centers_mm": 0.5 * (x_edges[:-1] + x_edges[1:]) * 1e3,
        "z_centers_mm": 0.5 * (z_edges[:-1] + z_edges[1:]) * 1e3,
        "vx_lab_mm_s": vx_lab * 1e3,
        "vz_lab_mm_s": vz_lab * 1e3,
        "vx_rel_mm_s": vx_rel * 1e3,
        "vz_rel_mm_s": vz_rel * 1e3,
    }


# ---------------------------------------------------------------------------
# Plotting & validation gates
# ---------------------------------------------------------------------------
def evaluate_and_plot() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    fig8_al = analyze_fig8_case("escano_fig8_al")
    fig8_gr = analyze_fig8_case("escano_fig8_gr")
    e67 = analyze_escano_heap("escano_67um", 67e-6, 120e-6, 0.04, 0.195)
    e23 = analyze_escano_heap("escano_23um", 23e-6, 80e-6, 0.025, 0.118)
    n40 = analyze_nist_pst("nist_pst_40um", 40e-6, 38.4e-6, 0.00040, 0.060)
    n100 = analyze_nist_pst("nist_pst_100um", 100e-6, 0.0, 0.00040, 0.060)

    gates: list[dict[str, Any]] = []

    def add_gate(name: str, measured: str, target: str, passed: bool, status: str = "") -> None:
        verdict = status if status else ("PASS" if passed else "FAIL")
        gates.append({"name": name, "measured": measured, "target": target, "verdict": verdict})

    # ------------------------------------------------------------------
    # Pass-band policy (one rule for every Escano observable):
    #   PASS iff |DIRT time-mean - Escano mean| <= 2 * (Escano reported SD).
    # The SDs are the paper's own frame-to-frame fluctuation SDs (Results,
    # Figs. 3-6), so the band is "inside the experiment's own 95% fluctuation
    # envelope". It is NOT tuned to the simulation output.
    # ------------------------------------------------------------------
    def band2(ref_mean: float, ref_sd: float) -> tuple[float, float]:
        return ref_mean - 2.0 * ref_sd, ref_mean + 2.0 * ref_sd

    def in_band(val: float, lo: float, hi: float) -> bool:
        return math.isfinite(val) and lo <= val <= hi

    # Gate 1: Escano Fig. 8 boundary friction (Al and Graphite).
    # VERIFICATION tier: the wall friction parameters were chosen so that the
    # geometric mix equals Escano's measured mu; this gate checks that DIRT's
    # wall contact reproduces mu = -a/g for a lone sliding 67 um sphere.
    if fig8_al and fig8_gr:
        al_ok = abs(fig8_al["mu_measured"] - ESCANO_REF["mu_al"]) <= 0.0125
        gr_ok = abs(fig8_gr["mu_measured"] - ESCANO_REF["mu_gr"]) <= 0.009
        add_gate(
            "Escano Fig. 8 boundary friction (Al / Graphite) [verification]",
            f"mu_Al={fig8_al['mu_measured']:.4f} (a={fig8_al['accel_m_s2']:.3f} m/s^2), "
            f"mu_gr={fig8_gr['mu_measured']:.4f} (a={fig8_gr['accel_m_s2']:.3f} m/s^2)",
            "mu_Al=0.25 +/- 5%, mu_gr=0.18 +/- 5% (exp: a=-2.5, -1.8 m/s^2)",
            al_ok and gr_ok,
        )

    # Gates 2-9: Escano 67 um and 23 um heap observables.
    for tag, res in (("67um", e67), ("23um", e23)):
        ref = ESCANO_REF[tag]
        label = "67 um" if tag == "67um" else "23 um"
        if not res:
            add_gate(f"Escano {label} heap observables", "no steady heap snapshots", "-", False, "WITHHELD")
            continue
        lo, hi = band2(ref["aor_mean_deg"], ref["aor_std_deg"])
        add_gate(
            f"Escano Fig. 3 dynamic AoR ({label} 316L)",
            f"{res['aor_mean_deg']:.1f} +/- {res['aor_std_deg']:.1f} deg (n={res['n_snaps']})",
            f"[{lo:.0f}, {hi:.0f}] deg (exp: {ref['aor_mean_deg']:.0f} +/- {ref['aor_std_deg']:.0f} deg)",
            in_band(res["aor_mean_deg"], lo, hi),
        )
        lo, hi = band2(ref["ra_mean_um"], ref["ra_std_um"])
        add_gate(
            f"Escano Fig. 4 slope roughness Ra ({label} 316L)",
            f"{res['ra_mean_um']:.1f} +/- {res['ra_std_um']:.1f} um (Ra/d={res['ra_over_d']:.2f})",
            f"[{max(lo, 0.0):.0f}, {hi:.0f}] um (exp: {ref['ra_mean_um']:.0f} +/- {ref['ra_std_um']:.0f} um)",
            in_band(res["ra_mean_um"], lo, hi),
        )
        lo, hi = band2(ref["v_slope_mean_mm_s"], ref["v_slope_std_mm_s"])
        add_gate(
            f"Escano Fig. 5 slope surface flow speed ({label} 316L)",
            f"{res['v_slope_mean_mm_s']:.1f} +/- {res['v_slope_std_mm_s']:.1f} mm/s",
            f"[{lo:.0f}, {hi:.0f}] mm/s (exp: {ref['v_slope_mean_mm_s']:.0f} +/- {ref['v_slope_std_mm_s']:.0f} mm/s)",
            in_band(res["v_slope_mean_mm_s"], lo, hi),
        )
        if tag == "67um":
            # Escano Fig. 6: cluster B ("hard") 67 +/- 15 mm/s is the tighter of
            # the two reported clusters; cluster A is 73 +/- 23 mm/s.
            lo, hi = band2(ref["v_cluster_hard_mm_s"], ref["v_cluster_hard_std_mm_s"])
            add_gate(
                "Escano Fig. 6 cluster/wavefront speed (67 um 316L)",
                f"{res['v_cluster_mean_mm_s']:.1f} +/- {res['v_cluster_std_mm_s']:.1f} mm/s (n={res['n_clusters']})",
                f"[{lo:.0f}, {hi:.0f}] mm/s (exp: B 67 +/- 15, A 73 +/- 23 mm/s)",
                in_band(res["v_cluster_mean_mm_s"], lo, hi),
            )
    if e67 and e23:
        aor_trend = e23["aor_mean_deg"] > e67["aor_mean_deg"]
        speed_trend = e67["v_slope_mean_mm_s"] > e23["v_slope_mean_mm_s"]
        ra_trend = e23["ra_over_d"] > e67["ra_over_d"]
        add_gate(
            "Escano PSD trends (23 um vs 67 um)",
            f"dAoR={e23['aor_mean_deg'] - e67['aor_mean_deg']:+.1f} deg, "
            f"dv_slope={e67['v_slope_mean_mm_s'] - e23['v_slope_mean_mm_s']:+.1f} mm/s, "
            f"Ra/d: {e23['ra_over_d']:.2f} vs {e67['ra_over_d']:.2f}",
            "AoR(23)>AoR(67), v_slope(67)>v_slope(23), (Ra/d)(23)>(Ra/d)(67)",
            aor_trend and speed_trend and ra_trend,
        )

    # Gate: NIST PST (NIST.AMS.100-56). The report publishes NO quantitative
    # layer density, PSD shift or velocity magnitudes (Sec. 4.1-4.3 describe
    # methods only; Sec. 3 gives Figs. 10-11 as colour maps). The only
    # checkable statement is qualitative (Sec. 3): "the fastest flow response
    # occurs several layers above the spread layer and also along the recoater
    # blade wall and the heap incline". We test: the lab-frame speed maximum
    # lies in front of the blade (x_rel > 0) and at z_rel >= gap + 2*D50.
    for nm, res, gap_um in (("40 um gap", n40, 40.0), ("100 um gap", n100, 100.0)):
        if not res:
            add_gate(f"NIST PST Sec. 3 flow structure ({nm})", "not run", "-", False, "WITHHELD")
            continue
        loc = res.get("max_lab_speed_loc_mm")
        if loc is None:
            add_gate(f"NIST PST Sec. 3 flow structure ({nm})", "no velocity field", "-", False, "WITHHELD")
            continue
        z_req = (gap_um + 2.0 * NIST_REF["d50_um"]) * 1e-3
        ok = loc[0] > 0.0 and loc[1] >= z_req
        add_gate(
            f"NIST PST Sec. 3 flow structure ({nm}) [qualitative]",
            f"max lab |v|={res['max_lab_speed_mm_s']:.0f} mm/s at x-x_blade={loc[0]:.2f} mm, z={loc[1]:.2f} mm",
            f"in front of blade and z >= gap+2*D50 = {z_req:.3f} mm",
            ok,
        )
    if n40 and n100:
        add_gate(
            "NIST PST Sec. 4 spread-layer solid fraction / PSD shift",
            f"phi(40um)={n40['phi_layer']:.3f}, phi(100um)={n100['phi_layer']:.3f}; "
            f"D50_layer(40um)={n40['d50_layer_um']:.1f} vs D50_feed={n40['d50_feed_um']:.1f} um",
            "no published reference value in NIST.AMS.100-56",
            False,
            "WITHHELD",
        )

    # Sensitivity-only runs (not gated): same 67 um packing, one parameter changed.
    sens: dict[str, Any] = {}
    for name, kw in SENSITIVITY_CASES.items():
        r = analyze_escano_heap(name, 67e-6, 120e-6, 0.04, 0.195)
        if r:
            sens[name] = {
                **kw,
                "aor_mean_deg": r["aor_mean_deg"],
                "aor_std_deg": r["aor_std_deg"],
                "ra_mean_um": r["ra_mean_um"],
                "v_slope_mean_mm_s": r["v_slope_mean_mm_s"],
                "v_cluster_mean_mm_s": r["v_cluster_mean_mm_s"],
                "frac_front_moving_gt_half_vblade": r["frac_front_moving_gt_half_vblade"],
                "ke_at_spread_start_J": spread_start_ke(name),
            }

    # Save machine-readable summary
    summary = {
        "fig8_al": fig8_al,
        "fig8_gr": fig8_gr,
        "escano_67um": {k: v for k, v in e67.items() if k != "rep_snap"},
        "escano_23um": {k: v for k, v in e23.items() if k != "rep_snap"},
        "nist_pst_40um": {
            k: v for k, v in n40.items() if not isinstance(v, np.ndarray)
        },
        "nist_pst_100um": {
            k: v for k, v in n100.items() if not isinstance(v, np.ndarray)
        },
        "ke_at_spread_start_J": {
            c: spread_start_ke(c) for c in ("escano_67um", "escano_23um", "nist_pst_40um", "nist_pst_100um")
        },
        "sensitivity_not_gated": sens,
        "gates": gates,
    }
    (BENCH_DIR / "results").mkdir(parents=True, exist_ok=True)
    (BENCH_DIR / "results" / "summary.json").write_text(json.dumps(summary, indent=2))

    # --- Plot 1: Escano Dynamic AoR & Slope Roughness ---
    if e67 or e23:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
        if e67:
            t_ms = np.array(e67["times_s"]) * 1e3
            ax1.plot(t_ms, e67["aor_deg_series"], "o-", color="#1f77b4", ms=4, label=f"DIRT 67 µm ({e67['aor_mean_deg']:.1f}° ± {e67['aor_std_deg']:.1f}°)")
        if e23:
            t_ms = np.array(e23["times_s"]) * 1e3
            ax1.plot(t_ms, e23["aor_deg_series"], "s-", color="#d62728", ms=4, label=f"DIRT 23 µm ({e23['aor_mean_deg']:.1f}° ± {e23['aor_std_deg']:.1f}°)")
        ax1.axhspan(34, 38, color="#1f77b4", alpha=0.15, label="Escano 67 µm exp (36° ± 2°)")
        ax1.axhline(36.0, color="#1f77b4", ls="--", lw=1.2)
        ax1.axhspan(41, 49, color="#d62728", alpha=0.15, label="Escano 23 µm exp (45° ± 4°)")
        ax1.axhline(45.0, color="#d62728", ls="--", lw=1.2)
        ax1.set_xlabel("Spreading time (ms)")
        ax1.set_ylabel("Dynamic angle of repose α (deg)")
        ax1.set_title("Escano et al. (2018) Fig. 3 — Dynamic Angle of Repose")
        ax1.grid(True, alpha=0.3)
        ax1.legend(fontsize=8, loc="best")

        labels = ["67 µm 316L", "23 µm 316L"]
        x_pos = np.arange(2)
        exp_ra_d = [ESCANO_REF["67um"]["ra_over_d"], ESCANO_REF["23um"]["ra_over_d"]]
        dirt_ra_d = [
            e67["ra_over_d"] if e67 else 0.0,
            e23["ra_over_d"] if e23 else 0.0,
        ]
        w = 0.34
        ax2.bar(x_pos - w / 2, exp_ra_d, w, color="#7f7f7f", alpha=0.8, label="Escano et al. (2018) Fig. 4")
        ax2.bar(x_pos + w / 2, dirt_ra_d, w, color=["#1f77b4", "#d62728"], alpha=0.85, label="DIRT (JKR + Type-C)")
        for xi, val in zip(x_pos - w / 2, exp_ra_d):
            ax2.text(xi, val + 0.02, f"{val:.2f}", ha="center", va="bottom", fontsize=9)
        for xi, val in zip(x_pos + w / 2, dirt_ra_d):
            if val > 0:
                ax2.text(xi, val + 0.02, f"{val:.2f}", ha="center", va="bottom", fontsize=9)
        ax2.set_xticks(x_pos)
        ax2.set_xticklabels(labels)
        ax2.set_ylabel("Normalized slope roughness Ra / d̄")
        ax2.set_title("Escano et al. (2018) Fig. 4 — Dimensionless Slope Roughness")
        ax2.set_ylim(0, max(1.15, max(dirt_ra_d + exp_ra_d) * 1.25))
        ax2.grid(True, axis="y", alpha=0.3)
        ax2.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "escano_repose_and_roughness.png", dpi=150)
        plt.close(fig)

    # --- Plot 2: Escano Slope & Cluster/Wavefront Speeds + Fig. 8 Friction ---
    if e67 or e23 or fig8_al:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4))
        cats = ["67 µm\nslope", "67 µm\ncluster/wave", "23 µm\nslope"]
        exp_means = [77.0, 67.0, 50.0]  # cluster: Escano Fig. 6 cluster B (hard)
        exp_errs = [7.0, 15.0, 14.0]
        dirt_means = [
            e67.get("v_slope_mean_mm_s", np.nan) if e67 else np.nan,
            e67.get("v_cluster_mean_mm_s", np.nan) if e67 else np.nan,
            e23.get("v_slope_mean_mm_s", np.nan) if e23 else np.nan,
        ]
        dirt_errs = [
            e67.get("v_slope_std_mm_s", 0.0) if e67 else 0.0,
            e67.get("v_cluster_std_mm_s", 0.0) if e67 else 0.0,
            e23.get("v_slope_std_mm_s", 0.0) if e23 else 0.0,
        ]
        xp = np.arange(len(cats))
        w = 0.34
        ax1.bar(xp - w / 2, exp_means, w, yerr=exp_errs, capsize=4, color="#7f7f7f", alpha=0.8, label="Escano et al. (2018) Figs. 5–6")
        ax1.bar(xp + w / 2, np.nan_to_num(dirt_means), w, yerr=dirt_errs, capsize=4, color=["#1f77b4", "#2ca02c", "#d62728"], alpha=0.85, label="DIRT")
        ax1.axhline(11.5, color="k", ls=":", lw=1.0, label="Blade speed (11.5 mm/s)")
        ax1.set_xticks(xp)
        ax1.set_xticklabels(cats)
        ax1.set_ylabel("Flow speed on slope (mm/s)")
        ax1.set_title("Escano et al. (2018) Figs. 5–6 — Slope & Cluster Speeds")
        ax1.grid(True, axis="y", alpha=0.3)
        ax1.legend(fontsize=8)

        # Right panel: Escano Fig. 8 boundary friction verification
        b_labels = ["316L / Aluminum\n(substrate & blade)", "316L / Graphite\n(side walls)"]
        xb_pos = np.arange(2)
        exp_mu = [0.25, 0.18]
        dirt_mu = [
            fig8_al.get("mu_measured", 0.0),
            fig8_gr.get("mu_measured", 0.0),
        ]
        ax2.bar(xb_pos - w / 2, exp_mu, w, color="#7f7f7f", alpha=0.8, label="Escano Fig. 8 measured")
        ax2.bar(xb_pos + w / 2, dirt_mu, w, color=["#ff7f0e", "#9467bd"], alpha=0.85, label="DIRT single-grain test")
        for xi, val in zip(xb_pos - w / 2, exp_mu):
            ax2.text(xi, val + 0.008, f"{val:.2f}", ha="center", va="bottom", fontsize=9)
        for xi, val in zip(xb_pos + w / 2, dirt_mu):
            if val > 0:
                ax2.text(xi, val + 0.008, f"{val:.3f}", ha="center", va="bottom", fontsize=9)
        ax2.set_xticks(xb_pos)
        ax2.set_xticklabels(b_labels)
        ax2.set_ylabel("Kinetic friction coefficient μ")
        ax2.set_ylim(0, 0.34)
        ax2.set_title("Escano et al. (2018) Fig. 8 — Boundary Friction")
        ax2.grid(True, axis="y", alpha=0.3)
        ax2.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "escano_slope_and_cluster_speeds.png", dpi=150)
        plt.close(fig)

    # --- Plot 3: Representative Heap Cross-Sections (mirroring Escano Fig. 2) ---
    if (e67 and e67.get("rep_snap")) or (e23 and e23.get("rep_snap")):
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
        for ax, res, title, color in (
            (axes[0], e67, "67 µm 316L (1:1 1.0 mm graphite channel)", "#1f77b4"),
            (axes[1], e23, "23 µm 316L (0.22 mm periodic y-slice)", "#d62728"),
        ):
            if res and res.get("rep_snap"):
                rs = res["rep_snap"]
                xb = rs["blade_x"] * 1e3
                ax.scatter(
                    (rs["x"] * 1e3),
                    (rs["z"] * 1e3),
                    s=np.clip((rs["r"] * 1e6) * 0.25, 2.5, 18.0),
                    c=color,
                    alpha=0.55,
                    edgecolors="none",
                )
                ax.plot(rs["slope_x"] * 1e3, rs["slope_z_fit"] * 1e3, "k--", lw=2.0, label=f"Fitted α = {rs['alpha_deg']:.1f}°")
                # Draw recoater blade outline
                gap_mm = rs["gap_height"] * 1e3
                ax.fill_between([xb - 0.35, xb], gap_mm, max(1.1, rs["z"].max() * 1e3 * 1.1), color="#444444", alpha=0.75, label="Al recoater blade")
                ax.set_xlim(max(0.0, xb - 0.8), xb + 2.0)
                ax.set_ylim(0.0, max(0.85, rs["z"].max() * 1e3 * 1.15))
                ax.set_xlabel("x (mm)")
                ax.set_ylabel("z (mm)")
                ax.set_title(f"{title} (t = {rs['time']*1e3:.0f} ms)")
                ax.legend(fontsize=8, loc="upper right")
                ax.grid(True, alpha=0.25)
            else:
                ax.set_title(f"{title} — not run")
        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "escano_heap_snapshots.png", dpi=150)
        plt.close(fig)

    # --- Plot 4: NIST PST (NIST.AMS.100-56) 2D PIV Fields & Spread Layer ---
    if n40 or n100:
        piv_case = n40 if n40 else n100
        fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.0, 4.2))
        X, Z = np.meshgrid(piv_case["x_centers_mm"], piv_case["z_centers_mm"])

        # Lab-frame velocity field (NIST Fig. 10)
        spd_lab = np.hypot(piv_case["vx_lab_mm_s"], piv_case["vz_lab_mm_s"])
        pcm1 = ax1.pcolormesh(X, Z, spd_lab, shading="auto", cmap="turbo", vmin=0, vmax=95)
        ax1.quiver(X, Z, piv_case["vx_lab_mm_s"], piv_case["vz_lab_mm_s"], color="white", scale=900, width=0.004)
        ax1.axvline(0.0, color="k", lw=2.0)
        ax1.set_xlabel("x − x_blade (mm)")
        ax1.set_ylabel("z − z_sub (mm)")
        ax1.set_title("NIST PST Fig. 10 — Lab-Frame Velocity (60 mm/s)")
        fig.colorbar(pcm1, ax=ax1, label="|v| (mm/s)")

        # Blade-frame velocity field (NIST Fig. 11)
        spd_rel = np.hypot(piv_case["vx_rel_mm_s"], piv_case["vz_rel_mm_s"])
        pcm2 = ax2.pcolormesh(X, Z, spd_rel, shading="auto", cmap="turbo", vmin=0, vmax=95)
        ax2.quiver(X, Z, piv_case["vx_rel_mm_s"], piv_case["vz_rel_mm_s"], color="white", scale=900, width=0.004)
        ax2.axvline(0.0, color="k", lw=2.0)
        ax2.set_xlabel("x − x_blade (mm)")
        ax2.set_ylabel("z − z_sub (mm)")
        ax2.set_title("NIST PST Fig. 11 — Blade-Frame Velocity")
        fig.colorbar(pcm2, ax=ax2, label="|v − v_blade| (mm/s)")

        # Spread-layer packing density & D50 shift (NIST Sec. 4)
        g_labels = ["40 µm gap\n(over rough bed)", "100 µm gap\n(smooth plate)"]
        xp = np.arange(2)
        phis = [
            n40["phi_layer"] if n40 else 0.0,
            n100["phi_layer"] if n100 else 0.0,
        ]
        bars = ax3.bar(xp, phis, width=0.45, color=["#ff7f0e", "#2ca02c"], alpha=0.85)
        for xi, val, res in zip(xp, phis, (n40, n100)):
            if res:
                ax3.text(
                    xi,
                    val + 0.015,
                    f"φ={val:.3f}\nnumber-median d={res['d50_layer_um']:.1f} µm",
                    ha="center",
                    va="bottom",
                    fontsize=8.5,
                )
        ax3.set_xticks(xp)
        ax3.set_xticklabels(g_labels)
        ax3.set_ylabel("Spread-layer solid fraction φ")
        ax3.set_ylim(0, max(0.65, max(phis) * 1.35))
        ax3.set_title("Spread layer (no NIST reference: WITHHELD)")
        ax3.grid(True, axis="y", alpha=0.3)

        fig.tight_layout()
        fig.savefig(PLOTS_DIR / "nist_pst_flow_and_layer.png", dpi=150)
        plt.close(fig)

    # Print gate summary table
    print("\n" + "=" * 78)
    print("bench_lpbf_recoating — Validation Gate Summary")
    print("=" * 78)
    n_pass = 0
    for g in gates:
        if g["verdict"] == "PASS":
            n_pass += 1
        print(f"  [{g['verdict']:4s}] {g['name']}")
        print(f"         Measured: {g['measured']}")
        print(f"         Target  : {g['target']}")
    print("=" * 78)
    print(f"Result: {n_pass}/{len(gates)} gates PASS")
    n_fail = sum(1 for g in gates if g["verdict"] == "FAIL")
    n_with = sum(1 for g in gates if g["verdict"] == "WITHHELD")
    print(f"         ({n_fail} FAIL, {n_with} WITHHELD)")
    for name, r in sens.items():
        print(
            f"  [SENSITIVITY, not gated] {name}: mu_r={r['rolling_friction']}, gamma={r['surface_energy']:.0e} J/m^2 -> "
            f"AoR={r['aor_mean_deg']:.1f} +/- {r['aor_std_deg']:.1f} deg, v_slope={r['v_slope_mean_mm_s']:.1f} mm/s, "
            f"Ra={r['ra_mean_um']:.1f} um"
        )
    return 0 if (gates and n_fail == 0) else 1


def main() -> int:
    args = sys.argv[1:]
    if not args:
        # Bounded smoke mode
        generate_all(SMOKE_CASES)
        run_cases(SMOKE_CASES)
        return evaluate_and_plot()

    cmd = args[0]
    rest = args[1:]
    no_build = "--no-build" in rest
    cases = [a for a in rest if not a.startswith("--")]

    if cmd == "generate":
        generate_all(cases or ALL_CASES)
        return 0
    if cmd == "run":
        run_cases(cases or ALL_CASES, no_build=no_build)
        return 0
    if cmd == "graph":
        return evaluate_and_plot()
    if cmd == "full":
        generate_all(ALL_CASES)
        run_cases(ALL_CASES, no_build=no_build)
        return evaluate_and_plot()

    print(f"Unknown command: {cmd}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
