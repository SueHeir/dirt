#!/usr/bin/env python3
"""
sweep.py — Reproducible benchmark driver, validator, and plotter for
`bench_chen2019_lpbf_powder_spreading`.

Replicates Chen et al. (2019), "Powder-spreading mechanisms in powder-bed-based
additive manufacturing: experiments and computational modeling", Acta Materialia
179 (2019) 158-171, doi:10.1016/j.actamat.2019.08.030.

Reference datasets (digitised from the paper PDF figures; Fig. 6 values spot-checked
against a 2.5x raster render of PDF page 18 to within ~0.5 pp):
  - Fig. 2a/2b: AISI 316L alloy powder size distributions (Sa-1..3, Sb-1..3)
  - Fig. 6a: Group I packing density rho_w vs layer gap H in {100, 140, 180} um
  - Fig. 6b: Group II packing density rho_w vs layer gap H in {60, 90, 120} um
  - Fig. 10c: Mono-size non-cohesive (gamma = 0) wall-effect control
  - Fig. 11a: Mono-size cohesive (gamma = 0.097 mJ/m^2) inflection at d* ~ 45 um
  - Plus a recoater speed sweep V in {50, 100, 150, 200} mm/s. The paper fixes
    V = 100 mm/s and has NO speed-sweep data; this is an INFO diagnostic only.

Usage:
  python3 sweep.py --generate-only           # generate all case configs
  python3 sweep.py --run                     # run all cases locally + validate + plot
  python3 sweep.py --plot-only               # validate existing results + regenerate plots
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parent.parent
CASES_DIR = BENCH_DIR / "cases"
# `results/` (not `data/`, which the repo .gitignore excludes) so the committed
# per-case summaries and verdict are versioned alongside the plots.
DATA_DIR = BENCH_DIR / "results"
PLOTS_DIR = BENCH_DIR / "plots"

# ---------------------------------------------------------------------------
# Exact Table 1 material parameters (AISI 316L stainless steel, Chen 2019)
# ---------------------------------------------------------------------------
RHO_316L = 7800.0       # kg/m^3
YOUNGS_MOD = 2.2e9      # Pa (2.2e3 MPa, 100x softened for Rayleigh dt)
POISSON = 0.3
RESTITUTION = 0.9
FRICTION = 0.62         # particle-particle and particle-wall; mu_r = 0
GAMMA_JKR = 9.7e-5      # J/m^2 (0.097 mJ/m^2)
GRAVITY = 9.8           # m/s^2
V_REF = 0.1             # m/s (100 mm/s)

# Setup v2 geometry knobs (not physics): conservative heap angle used only to
# size the domain, and the particle-x quantile main.rs takes as the heap toe.
TOE_ANGLE_DEG = 12.0
TOE_QUANTILE = 0.99

# ---------------------------------------------------------------------------
# Digitised PSD histograms from Fig. 2a & 2b (diameter_um, vol_frac)
# ---------------------------------------------------------------------------
PSD_VOL_HIST: dict[str, list[tuple[float, float]]] = {
    "Sa-1": [
        (50.7, 0.0057), (51.4, 0.0149), (52.4, 0.0228), (53.9, 0.0373),
        (54.7, 0.0496), (55.7, 0.0619), (56.6, 0.0777), (57.9, 0.0945),
        (59.2, 0.1147), (60.7, 0.1384), (62.4, 0.1666), (64.4, 0.1350),
        (67.3, 0.0809),
    ],
    "Sa-2": [
        (60.8, 0.0059), (61.3, 0.0093), (61.9, 0.0152), (62.3, 0.0199),
        (62.8, 0.0258), (63.3, 0.0318), (63.9, 0.0385), (64.5, 0.0470),
        (65.3, 0.0563), (66.3, 0.0682), (67.2, 0.0814), (68.3, 0.0954),
        (69.5, 0.1072), (71.0, 0.1132), (72.8, 0.1072), (74.6, 0.0853),
        (76.6, 0.0509), (79.0, 0.0297), (81.9, 0.0087),
    ],
    "Sa-3": [
        (69.4, 0.0085), (71.8, 0.0387), (74.3, 0.2050), (77.2, 0.2162),
        (80.5, 0.2050), (83.2, 0.1625), (86.3, 0.0979), (90.3, 0.0565),
        (94.8, 0.0097),
    ],
    # Sb-1: lower cutoff at d >= 10 um (retains 95.3% of mass; Chen 2019 p. 12
    # truncates fine tail for Rayleigh timestep tractability).
    "Sb-1": [
        (10.0, 0.0447), (12.2, 0.0619), (14.4, 0.0854), (17.1, 0.1132),
        (19.9, 0.1422), (23.0, 0.1754), (25.7, 0.1359), (28.5, 0.0984),
        (30.8, 0.0640), (33.4, 0.0320),
    ],
    "Sb-2": [
        (18.2, 0.0087), (19.3, 0.0149), (20.5, 0.0259), (22.0, 0.0487),
        (24.2, 0.0879), (26.9, 0.1307), (28.5, 0.1448), (30.2, 0.1476),
        (32.4, 0.1367), (34.9, 0.1107), (37.7, 0.0747), (40.6, 0.0409),
        (44.1, 0.0169), (48.3, 0.0059),
    ],
    "Sb-3": [
        (34.0, 0.0089), (36.5, 0.1640), (40.8, 0.2943), (46.1, 0.2380),
        (51.0, 0.1597), (56.7, 0.0872), (63.2, 0.0352), (70.4, 0.0126),
    ],
}

# ---------------------------------------------------------------------------
# Digitised packing densities from Chen et al. (2019) Fig. 6a & 6b
# (sample, H_um) -> (exp_pct, dem_pct)
# ---------------------------------------------------------------------------
CHEN_FIG6A: dict[tuple[str, int], tuple[float, float]] = {
    ("Sa-1", 180): (43.53, 41.79),
    ("Sa-1", 140): (42.10, 41.07),
    ("Sa-1", 100): (40.05, 36.77),
    ("Sa-2", 180): (39.62, 38.50),
    ("Sa-2", 140): (35.53, 34.53),
    ("Sa-2", 100): (30.01, 29.41),
    ("Sa-3", 180): (37.38, 37.29),
    ("Sa-3", 140): (32.67, 33.50),
    ("Sa-3", 100): (27.15, 28.17),
}

CHEN_FIG6B: dict[tuple[str, int], tuple[float, float]] = {
    ("Sb-1", 120): (30.04, 29.52),
    ("Sb-1",  90): (29.43, 30.24),
    ("Sb-1",  60): (27.19, 26.97),
    ("Sb-2", 120): (43.33, 43.24),
    ("Sb-2",  90): (41.09, 40.05),
    ("Sb-2",  60): (35.14, 34.74),
    ("Sb-3", 120): (45.38, 45.88),
    ("Sb-3",  90): (43.53, 41.50),
    ("Sb-3",  60): (37.19, 36.17),
}

# Digitised Fig. 11a (mono-size, H = 150 um, gamma = 0.097 mJ/m^2)
# d_um -> (Q_bar_pct, sigma_V)
# Note: Q_bar right axis maps [0, 1] -> [189.33, 77.01] pt
CHEN_FIG11A: dict[int, tuple[float, float]] = {
    10: (17.44, 0.418),
    30: (44.31, 0.249),
    45: (59.59, 0.186),
    55: (57.72, 0.218),
    70: (40.62, 0.286),
    90: (27.22, 0.400),
}

# Digitised Fig. 10c (mono-size, gamma = 0, H = 150 um)
# d_um -> Q_bar_pct
CHEN_FIG10C_H150: dict[int, float] = {
    20: 50.3,
    50: 41.3,
    80: 29.7,
}


def rayleigh_dt(r_min_m: float) -> float:
    """Chen et al. (2019) Eq. (7) Rayleigh critical timestep * 0.28."""
    g_mod = YOUNGS_MOD / (2.0 * (1.0 + POISSON))
    t_r = (math.pi * r_min_m / (0.163 * POISSON + 0.877)) * math.sqrt(RHO_316L / g_mod)
    return 0.28 * t_r


def vol_hist_to_number_weights(hist: list[tuple[float, float]]) -> tuple[list[float], list[float], float, float]:
    """Convert (d_um, vol_frac) histogram to (radii_m, number_weights, d_min_m, d_max_m)."""
    raw = [(d * 0.5e-6, vf / (d ** 3)) for d, vf in hist]
    tot = sum(w for _, w in raw)
    radii = [r for r, _ in raw]
    weights = [w / tot for _, w in raw]
    d_min = min(d for d, _ in hist) * 1e-6
    d_max = max(d for d, _ in hist) * 1e-6
    return radii, weights, d_min, d_max


def mean_particle_vol(radii: list[float], weights: list[float]) -> float:
    return sum((4.0 / 3.0) * math.pi * (r ** 3) * w for r, w in zip(radii, weights))


def build_case_spec(
    case_id: str,
    group: str,
    sample: str,
    layer_gap_um: int,
    blade_speed_mm_s: float = 100.0,
    gamma: float = GAMMA_JKR,
    mono_d_um: float | None = None,
) -> dict[str, Any]:
    h = layer_gap_um * 1e-6
    v = blade_speed_mm_s * 1e-3

    if mono_d_um is not None:
        r = 0.5 * mono_d_um * 1e-6
        radii = [r]
        weights = [1.0]
        d_min = mono_d_um * 1e-6
        d_max = mono_d_um * 1e-6
        d_mean = mono_d_um * 1e-6
    else:
        radii, weights, d_min, d_max = vol_hist_to_number_weights(PSD_VOL_HIST[sample])
        d_mean = sum(2.0 * r * w for r, w in zip(radii, weights))

    # Scale domain width W and axial ROI length proportionally to d_mean so every
    # case has >= 10 d_mean periodic width and >= 28 d_mean steady measurement span
    # while keeping particle count in the 2,500..6,500 range.
    w = max(10.0 * d_mean, 240.0e-6)
    w = min(w, 800.0e-6)
    l_meas = max(28.0 * d_mean, 700.0e-6)
    l_meas = min(l_meas, 2400.0e-6)

    # Geometry along X:
    #   pile block: [x_pile_lo, x_pile_hi]
    #   blade starts behind pile at x_blade_start = x_pile_lo - 50 um
    #   ramp-up zone after pile: [x_pile_hi, meas_x_low]
    #   steady measurement ROI: [meas_x_low, meas_x_high]
    #   blade stops at blade_end_x = meas_x_high + blade_thickness + 200 um
    blade_t = max(4.0 * d_max, 250.0e-6)
    x_pile_lo = 0.40e-3
    pile_len = max(12.0 * d_mean, 0.55e-3)
    pile_len = min(pile_len, 1.00e-3)
    x_pile_hi = x_pile_lo + pile_len
    x_blade_start = x_pile_lo - 40.0e-6
    meas_x_low = x_pile_hi + max(4.0 * d_max, 250.0e-6)
    meas_x_high = meas_x_low + l_meas
    blade_end_x = meas_x_high + blade_t + max(3.0 * d_max, 200.0e-6)
    x_domain_lo = x_blade_start - blade_t - 0.30e-3

    # Size initial pile so it holds ~2.4x the maximum bed solid volume over
    # [x_pile_lo, blade_end_x] (guaranteeing excess pile remains at end!).
    v_p = mean_particle_vol(radii, weights)
    target_bed_solid = 0.50 * (blade_end_x - x_pile_lo) * w * h
    n_particles = int(math.ceil(2.3 * target_bed_solid / v_p))
    n_particles = max(n_particles, 1600)
    n_particles = min(n_particles, 7500)

    # Setup v2 (see README "Setup history"): there is no front gate. The pile
    # falls and slumps to rest during the settling stage, so the blade meets a
    # resting heap instead of a column that is still collapsing. main.rs moves
    # the ROI (and the blade end with it) to just past the heap toe at blade
    # start. The domain and spreading time are sized for a conservative toe:
    # a one-sided heap of cross-section A = V_solid / (0.58 W) leaning on the
    # back gate at TOE_ANGLE_DEG, shallower than the 17.7-21 deg repose angles
    # DIRT gives for similar unrolled 316L spheres (bench_lpbf_recoating).
    toe_margin = max(4.0 * d_max, 250.0e-6)
    solid_vol_pile = n_particles * v_p
    a_heap = solid_vol_pile / (0.58 * w)
    l_toe = math.sqrt(2.0 * a_heap / math.tan(math.radians(TOE_ANGLE_DEG)))
    x_toe_est = x_pile_lo + l_toe
    x_limit = max(blade_end_x, x_toe_est + toe_margin + (blade_end_x - meas_x_low))
    x_domain_hi = x_limit + pile_len + 0.50e-3

    # Insertion block height: loose packing ~0.22 during random non-overlapping insert
    solid_vol = n_particles * v_p
    z_insert_hi = max(solid_vol / (0.20 * pile_len * w) + 2.0 * d_max, 6.0 * h)
    z_domain_hi = z_insert_hi + 0.5e-3

    dt = rayleigh_dt(0.5 * d_min)
    # Round dt to clean 2 significant digits
    exp = math.floor(math.log10(dt))
    dt = math.floor(dt / (10 ** (exp - 1))) * (10 ** (exp - 1))

    # Settling time: free fall from z_insert_hi/2 + settle damping
    t_settle = math.sqrt(2.0 * z_insert_hi / GRAVITY) * 1.15
    t_settle = max(t_settle, 0.008)
    # plus the slump: twice the free-fall time of the settled pile height, >= 25 ms
    h_pile = solid_vol_pile / (0.58 * pile_len * w)
    t_settle += max(2.0 * math.sqrt(2.0 * h_pile / GRAVITY), 0.025)
    steps_settle = int(math.ceil(t_settle / dt))

    # Spreading time: exact travel + 5% margin
    t_spread = ((x_limit - x_blade_start) / v) * 1.05
    steps_spread = int(math.ceil(t_spread / dt))

    # Relaxing time: 1.0 ms
    steps_relax = max(int(math.ceil(0.001 / dt)), 4000)

    return {
        "case_id": case_id,
        "group": group,
        "sample": sample,
        "layer_gap_um": layer_gap_um,
        "blade_speed_mm_s": blade_speed_mm_s,
        "gamma": gamma,
        "mono_d_um": mono_d_um,
        "d_mean_um": d_mean * 1e6,
        "radii": radii,
        "weights": weights,
        "d_min": d_min,
        "d_max": d_max,
        "w": w,
        "l_meas": l_meas,
        "blade_t": blade_t,
        "x_domain_lo": x_domain_lo,
        "x_domain_hi": x_domain_hi,
        "z_domain_hi": z_domain_hi,
        "x_pile_lo": x_pile_lo,
        "x_pile_hi": x_pile_hi,
        "z_insert_hi": z_insert_hi,
        "x_blade_start": x_blade_start,
        "meas_x_low": meas_x_low,
        "meas_x_high": meas_x_high,
        "blade_end_x": blade_end_x,
        "x_limit": x_limit,
        "toe_margin": toe_margin,
        "n_particles": n_particles,
        "dt": dt,
        "steps_settle": steps_settle,
        "steps_spread": steps_spread,
        "steps_relax": steps_relax,
    }


def all_cases() -> list[dict[str, Any]]:
    cases: list[dict[str, Any]] = []
    # Sweep 1: Group I (Fig. 6a) — Sa-1, Sa-2, Sa-3 x H = 100, 140, 180 um
    for sample in ["Sa-1", "Sa-2", "Sa-3"]:
        for h in [100, 140, 180]:
            cid = f"g1_{sample.lower().replace('-', '')}_h{h}"
            cases.append(build_case_spec(cid, "group1", sample, h, 100.0, GAMMA_JKR))

    # Sweep 2: Group II (Fig. 6b) — Sb-1, Sb-2, Sb-3 x H = 60, 90, 120 um
    for sample in ["Sb-1", "Sb-2", "Sb-3"]:
        for h in [60, 90, 120]:
            cid = f"g2_{sample.lower().replace('-', '')}_h{h}"
            cases.append(build_case_spec(cid, "group2", sample, h, 100.0, GAMMA_JKR))

    # Sweep 3: Mono-size cohesion inflection (Fig. 11a) — H = 150 um, gamma = 0.097 mJ/m^2
    for d in [20, 30, 45, 55, 70, 90]:
        cid = f"mono_coh_d{d}_h150"
        cases.append(build_case_spec(cid, "mono_coh", f"d={d}um", 150, 100.0, GAMMA_JKR, mono_d_um=float(d)))

    # Sweep 3b: Non-cohesive wall-effect control (Fig. 10c) — H = 150 um, gamma = 0
    for d in [30, 50, 80]:
        cid = f"mono_dry_d{d}_h150"
        cases.append(build_case_spec(cid, "mono_dry", f"d={d}um", 150, 100.0, 0.0, mono_d_um=float(d)))

    # Sweep 4: Recoater speed sweep (Sa-2, H = 140 um, V = 50, 150, 200 mm/s; V = 100 reused from g1_sa2_h140)
    for v_mm_s in [50.0, 150.0, 200.0]:
        cid = f"speed_sa2_h140_v{int(v_mm_s)}"
        cases.append(build_case_spec(cid, "speed", "Sa-2", 140, v_mm_s, GAMMA_JKR))

    return cases


def write_case_toml(spec: dict[str, Any]) -> Path:
    cdir = CASES_DIR / spec["case_id"]
    out_dir = cdir / "out"
    cdir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    if len(spec["radii"]) == 1:
        radius_line = f'radius = {spec["radii"][0]:.6e}'
    else:
        vals = ", ".join(f"{r:.6e}" for r in spec["radii"])
        wts = ", ".join(f"{w:.6f}" for w in spec["weights"])
        radius_line = f'radius = {{ distribution = "discrete", values = [{vals}], weights = [{wts}] }}'

    h = spec["layer_gap_um"] * 1e-6
    bin_size = max(2.2 * spec["d_max"], 60.0e-6)
    x_bs = spec["x_blade_start"]
    bt = spec["blade_t"]
    r_max = 0.5 * spec["d_max"]
    sample_int = max(spec["steps_spread"] // 250, 500)
    rel_out = os.path.relpath(out_dir, REPO_ROOT)

    adhesion_line = 'adhesion_model = "jkr_full"' if spec["gamma"] > 0.0 else 'adhesion_model = "jkr"'

    # The insertion block is inset by r_max in the periodic Y direction. DIRT's
    # random-insert overlap test (dirt_atom insert/sampling.rs SpatialHash::has_overlap)
    # only searches the +/-1 hash-cell neighbourhood by raw cell key, so a candidate
    # near y = 0 never sees a particle near y = W through the periodic boundary
    # unless the box is < ~3 cells wide. Without the inset ~10% overlaps are
    # created across y = 0/W, the pile explodes at step 1 and >25% of particles
    # leave the domain during settling (measured: 2362 -> 1739 for g1_sa2_h140).
    toml_text = f"""# Auto-generated by sweep.py — {spec['case_id']}
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = {spec['x_domain_lo']:.6e}
x_high = {spec['x_domain_hi']:.6e}
y_low = 0.0
y_high = {spec['w']:.6e}
z_low = 0.0
z_high = {spec['z_domain_hi']:.6e}
boundary_x = "fixed"
boundary_y = "periodic"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = {bin_size:.6e}

[gravity]
gz = -{GRAVITY}

[dem]
contact_model = "hertz"
{adhesion_line}

[[dem.materials]]
name = "steel316l"
youngs_mod = {YOUNGS_MOD:.6e}
poisson_ratio = {POISSON}
restitution = {RESTITUTION}
friction = {FRICTION}
surface_energy = {spec['gamma']:.6e}

[[particles.insert]]
material = "steel316l"
count = {spec['n_particles']}
density = {RHO_316L}
{radius_line}
region = {{ type = "block", min = [{spec['x_pile_lo'] + r_max:.6e}, {r_max:.6e}, {r_max:.6e}], max = [{spec['x_pile_hi'] - r_max:.6e}, {spec['w'] - r_max:.6e}, {spec['z_insert_hi']:.6e}] }}

[[wall]]
name = "baseplate"
point_z = 0.0
normal_z = 1.0
material = "steel316l"

[[wall]]
name = "pile_back"
point_x = {spec['x_pile_lo']:.6e}
normal_x = 1.0
material = "steel316l"

[[wall]]
name = "blade_front"
point_x = {x_bs:.6e}
normal_x = 1.0
material = "steel316l"
bound_x_low = {x_bs - 0.5*bt:.6e}
bound_x_high = {x_bs + 2.0*r_max:.6e}
bound_z_low = {h:.6e}
bound_z_high = {spec['z_domain_hi']:.6e}

[[wall]]
name = "blade_bottom"
point_z = {h:.6e}
normal_z = -1.0
material = "steel316l"
bound_x_low = {x_bs - bt:.6e}
bound_x_high = {x_bs:.6e}
bound_z_low = 0.0
bound_z_high = {h + 0.5*bt:.6e}

[[wall]]
name = "blade_back"
point_x = {x_bs - bt:.6e}
normal_x = -1.0
material = "steel316l"
bound_x_low = {x_bs - bt - 2.0*r_max:.6e}
bound_x_high = {x_bs - 0.5*bt:.6e}
bound_z_low = {h:.6e}
bound_z_high = {spec['z_domain_hi']:.6e}

[chen2019_spreading]
layer_gap = {h:.6e}
blade_speed = {spec['blade_speed_mm_s'] * 1e-3:.6e}
blade_thickness = {bt:.6e}
blade_start_x = {x_bs:.6e}
blade_end_x = {spec['blade_end_x']:.6e}
blade_top_z = {spec['z_domain_hi']:.6e}
domain_width = {spec['w']:.6e}
meas_x_low = {spec['meas_x_low']:.6e}
meas_x_high = {spec['meas_x_high']:.6e}
n_enclosures = 10
bulk_density = {RHO_316L}
surface_grid_dx = {max(spec['d_mean_um'] * 1e-6, 20.0e-6):.6e}
sample_interval = {sample_int}
relax_write_interval = {spec['steps_relax']}
max_radius = {r_max:.6e}
roi_after_toe = true
toe_quantile = {TOE_QUANTILE}
toe_margin = {spec['toe_margin']:.6e}
x_limit = {spec['x_limit']:.6e}

[output]
dir = "{rel_out}"

[[run]]
name = "settling"
steps = {spec['steps_settle']}
thermo = {max(spec['steps_settle'] // 2, 1000)}
dt = {spec['dt']:.6e}

[[run]]
name = "spreading"
steps = {spec['steps_spread']}
thermo = {max(spec['steps_spread'] // 4, 5000)}
dt = {spec['dt']:.6e}

[[run]]
name = "relaxing"
steps = {spec['steps_relax']}
thermo = {spec['steps_relax']}
dt = {spec['dt']:.6e}
"""
    cfg_path = cdir / "config.toml"
    cfg_path.write_text(toml_text)
    return cfg_path


def _requested_count(cid: str) -> int | None:
    """Particle count requested by the case's [[particles.insert]] block."""
    cfg = CASES_DIR / cid / "config.toml"
    if not cfg.exists():
        return None
    for line in cfg.read_text().splitlines():
        if line.strip().startswith("count ="):
            return int(line.split("=", 1)[1])
    return None


def load_results(cases: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Per-case summaries: cases/<id>/out/summary.json when present, otherwise
    the committed row in results/sweep_results.json (run outputs are not
    versioned; the committed table is the record of earlier runs)."""
    committed: dict[str, dict[str, Any]] = {}
    cpath = DATA_DIR / "sweep_results.json"
    if cpath.exists():
        committed = {r["case_id"]: r for r in json.loads(cpath.read_text())}
    results: dict[str, dict[str, Any]] = {}
    for spec in cases:
        cid = spec["case_id"]
        spath = CASES_DIR / cid / "out" / "summary.json"
        data = None
        if spath.exists():
            data = json.loads(spath.read_text())
        elif cid in committed:
            data = dict(committed[cid])
        if data is not None:
            n_req = _requested_count(cid)
            if n_req:
                # INFO only: particles still in the domain at the end, as a share
                # of those inserted (losses leave through the fixed x boundaries).
                data["particles_retained_pct"] = 100.0 * data["n_particles_total"] / n_req
            data["case_id"] = cid
            data["group"] = spec["group"]
            data["sample"] = spec["sample"]
            data["gamma"] = spec["gamma"]
            data["d_mean_um"] = spec["d_mean_um"]
            data["mono_d_um"] = spec["mono_d_um"]
            results[cid] = data
    return results


def evaluate_gates(results: dict[str, dict[str, Any]]) -> dict[str, Any]:
    gates: list[dict[str, Any]] = []

    def add_gate(name: str, passed: bool | None, measured: str, criterion: str, verdict: str | None = None) -> None:
        gates.append({
            "name": name,
            "verdict": verdict if verdict else ("PASS" if passed else "FAIL"),
            "measured": measured,
            "criterion": criterion,
        })

    # Gate 1: Group I quantitative packing density MAE vs Chen Fig. 6a DEM & Exp
    g1_dem_errs, g1_exp_errs = [], []
    g1_h_mono = True
    g1_size_order = True
    for s in ["Sa-1", "Sa-2", "Sa-3"]:
        vals_h = []
        for h in [100, 140, 180]:
            cid = f"g1_{s.lower().replace('-', '')}_h{h}"
            if cid in results:
                rho = results[cid]["packing_density_pct"]
                vals_h.append(rho)
                exp_v, dem_v = CHEN_FIG6A[(s, h)]
                g1_exp_errs.append(abs(rho - exp_v))
                g1_dem_errs.append(abs(rho - dem_v))
        if len(vals_h) == 3 and not (vals_h[0] < vals_h[1] < vals_h[2]):
            g1_h_mono = False
    for h in [100, 140, 180]:
        cids = [f"g1_sa{k}_h{h}" for k in (1, 2, 3)]
        if all(c in results for c in cids):
            rhos = [results[c]["packing_density_pct"] for c in cids]
            if not (rhos[0] > rhos[1] > rhos[2]):
                g1_size_order = False

    if len(g1_dem_errs) == 9:
        mae_dem = sum(g1_dem_errs) / len(g1_dem_errs)
        mae_exp = sum(g1_exp_errs) / len(g1_exp_errs)
        add_gate(
            "Group I packing density MAE vs Chen Fig. 6a",
            mae_dem <= 6.0 and mae_exp <= 6.0,
            f"MAE vs DEM = {mae_dem:.2f} pp, vs Exp = {mae_exp:.2f} pp",
            "MAE <= 6.0 percentage points (pp)",
        )
        add_gate(
            "Group I layer-gap monotonicity (rho_w increases with H)",
            g1_h_mono,
            "all 3 samples strictly increasing H=100<140<180" if g1_h_mono else "non-monotonic",
            "strictly increasing for Sa-1, Sa-2, Sa-3",
        )
        add_gate(
            "Group I wall-effect size ordering (Sa-1 > Sa-2 > Sa-3)",
            g1_size_order,
            "Sa-1 > Sa-2 > Sa-3 at all H" if g1_size_order else "violated",
            "Sa-1 > Sa-2 > Sa-3 at H=100, 140, 180 um",
        )

    # Gate 2: Group II quantitative packing density MAE vs Chen Fig. 6b + cohesion reversal
    g2_dem_errs, g2_exp_errs = [], []
    g2_h_mono = True
    g2_size_order = True
    for s in ["Sb-1", "Sb-2", "Sb-3"]:
        vals_h = []
        for h in [60, 90, 120]:
            cid = f"g2_{s.lower().replace('-', '')}_h{h}"
            if cid in results:
                rho = results[cid]["packing_density_pct"]
                vals_h.append(rho)
                exp_v, dem_v = CHEN_FIG6B[(s, h)]
                g2_exp_errs.append(abs(rho - exp_v))
                g2_dem_errs.append(abs(rho - dem_v))
        if len(vals_h) == 3 and not (vals_h[0] < vals_h[1] < vals_h[2]):
            g2_h_mono = False
    for h in [60, 90, 120]:
        cids = [f"g2_sb{k}_h{h}" for k in (1, 2, 3)]
        if all(c in results for c in cids):
            rhos = [results[c]["packing_density_pct"] for c in cids]
            if not (rhos[0] < rhos[1] < rhos[2]):
                g2_size_order = False

    if len(g2_dem_errs) == 9:
        mae_dem = sum(g2_dem_errs) / len(g2_dem_errs)
        mae_exp = sum(g2_exp_errs) / len(g2_exp_errs)
        add_gate(
            "Group II packing density MAE vs Chen Fig. 6b",
            mae_dem <= 7.0 and mae_exp <= 7.0,
            f"MAE vs DEM = {mae_dem:.2f} pp, vs Exp = {mae_exp:.2f} pp",
            "MAE <= 7.0 percentage points (pp)",
        )
        add_gate(
            "Group II layer-gap monotonicity (rho_w increases with H)",
            g2_h_mono,
            "all 3 samples strictly increasing H=60<90<120" if g2_h_mono else "non-monotonic",
            "strictly increasing for Sb-1, Sb-2, Sb-3",
        )
        add_gate(
            "Group II cohesion-reversal ordering (Sb-1 < Sb-2 < Sb-3)",
            g2_size_order,
            "Sb-1 < Sb-2 < Sb-3 at all H" if g2_size_order else "violated",
            "Sb-1 < Sb-2 < Sb-3 at H=60, 90, 120 um",
        )

    # Gate 3: Mono-size cohesion inflection (Fig. 11a) vs non-cohesive control (Fig. 10c)
    coh_pts = []
    for d in [20, 30, 45, 55, 70, 90]:
        cid = f"mono_coh_d{d}_h150"
        if cid in results:
            coh_pts.append((d, results[cid]["packing_density_pct"]))
    if len(coh_pts) >= 5:
        peak_d, peak_rho = max(coh_pts, key=lambda x: x[1])
        is_interior_peak = 30 <= peak_d <= 55 and peak_rho > coh_pts[0][1] and peak_rho > coh_pts[-1][1]
        add_gate(
            "Cohesion-wall inflection peak near d* ~ 45 um (Fig. 11a)",
            is_interior_peak,
            f"peak at d={peak_d} um (rho_w={peak_rho:.2f}% > d={coh_pts[0][0]}:{coh_pts[0][1]:.2f}%, d={coh_pts[-1][0]}:{coh_pts[-1][1]:.2f}%)",
            "interior peak in [30, 55] um (Chen d* ~ 45 um)",
        )

    dry_cids = [f"mono_dry_d{d}_h150" for d in (30, 50, 80)]
    # Both halves of this gate need data: a missing cohesive d=30 case must make the
    # gate WITHHELD (below), not silently score as FAIL via a placeholder value.
    if all(c in results for c in dry_cids) and "mono_coh_d30_h150" in results:
        dry_rhos = [results[c]["packing_density_pct"] for c in dry_cids]
        dry_mono = dry_rhos[0] > dry_rhos[1] > dry_rhos[2]
        coh_d30 = results["mono_coh_d30_h150"]["packing_density_pct"]
        coh_drop = dry_rhos[0] > coh_d30
        add_gate(
            "Non-cohesive control (gamma=0) monotonic & denser at d=30 um (Fig. 10c)",
            dry_mono and coh_drop,
            f"dry d=30/50/80: {dry_rhos[0]:.1f}/{dry_rhos[1]:.1f}/{dry_rhos[2]:.1f}% vs coh d=30: {coh_d30:.1f}%",
            "strictly decreasing with d and dry(30) > coh(30)",
        )

    # Gate 4: Spatial uniformity (stress-dip invariance) & excess-pile audit
    if results:
        all_pile_ok = all(r["n_pile_remaining"] > 0 for r in results.values())
        g1_cvs = [results[c]["enclosure_cv"] for c in results if results[c]["group"] == "group1"]
        mean_cv = sum(g1_cvs) / len(g1_cvs) if g1_cvs else 1.0
        add_gate(
            "Excess-pile audit & axial uniformity (Fig. 5b)",
            all_pile_ok and mean_cv <= 0.15,
            f"pile_rem>0: {sum(1 for r in results.values() if r['n_pile_remaining']>0)}/{len(results)}, Group I mean CV={mean_cv:.3f}",
            "all cases retain excess pile and mean CV <= 0.15",
        )

    # INFO: particle retention. Not a gate (no reference); it qualifies the
    # excess-pile audit above, because particles that leave the domain through
    # the fixed x boundary are not counted in n_pile_remaining.
    ret = [r["particles_retained_pct"] for r in results.values() if "particles_retained_pct" in r]
    if ret:
        add_gate(
            "Particle retention (in-domain at end / inserted) [diagnostic]",
            None,
            f"min/mean/max = {min(ret):.1f}/{sum(ret)/len(ret):.1f}/{max(ret):.1f}% over {len(ret)} cases",
            "informational only; losses exit through the fixed x boundaries",
            verdict="INFO",
        )

    # INFO: setup-v2 heap audit. main.rs places the ROI past the toe of the
    # resting heap; if the toe lies beyond the domain budget the ROI is clamped
    # and powder is already inside it when the blade starts, i.e. the blade does
    # not spread from a heap over a clean plate there (see README "Setup v2").
    v2 = [r for r in results.values() if "roi_clamped" in r]
    if v2:
        n_cl = sum(1 for r in v2 if r["roi_clamped"])
        pre = [r["n_in_roi_at_blade_start"] / max(r.get("n_particles_total", 1), 1) * 100.0 for r in v2]
        add_gate(
            "Heap at rest behind the ROI at blade start (setup v2) [diagnostic]",
            None,
            f"ROI clamped in {n_cl}/{len(v2)} cases; powder already in ROI at blade start "
            f"min/mean/max = {min(pre):.0f}/{sum(pre)/len(pre):.0f}/{max(pre):.0f}% of final in-domain count",
            "informational; 0 clamped and ~0% pre-ROI powder would mean the blade meets a resting heap over a clean plate",
            verdict="INFO",
        )

    # Gate 5: Recoater speed sweep trend (V = 50..200 mm/s)
    spd_map = [
        (50, "speed_sa2_h140_v50"),
        (100, "g1_sa2_h140"),
        (150, "speed_sa2_h140_v150"),
        (200, "speed_sa2_h140_v200"),
    ]
    if all(cid in results for _, cid in spd_map):
        s_rhos = [results[cid]["packing_density_pct"] for _, cid in spd_map]
        trend_ok = s_rhos[0] >= s_rhos[-1]
        # Chen et al. (2019) fix V = 100 mm/s (Sec. 2.2, Sec. 3); the PDF contains
        # no speed-sweep data, so this is an INFO diagnostic, not a validation gate.
        rqs = [results[cid]["surface_rq_um"] for _, cid in spd_map]
        add_gate(
            "Recoater speed sweep (V=50..200 mm/s, Sa-2 H=140 um) [no PDF reference]",
            None,
            f"rho_w(50/100/150/200) = {'/'.join(f'{x:.1f}' for x in s_rhos)}%, "
            f"Rq = {'/'.join(f'{x:.1f}' for x in rqs)} um, rho_w(50)>=rho_w(200): {trend_ok}",
            "informational only (Chen 2019 uses V = 100 mm/s throughout)",
            verdict="INFO",
        )

    # Any gate that could not be evaluated because cases are missing (e.g. a run hit
    # its wall-clock cap before writing summary.json) is reported as WITHHELD.
    expected = {
        "Group I packing density MAE vs Chen Fig. 6a": [f"g1_sa{k}_h{h}" for k in (1, 2, 3) for h in (100, 140, 180)],
        "Group II packing density MAE vs Chen Fig. 6b": [f"g2_sb{k}_h{h}" for k in (1, 2, 3) for h in (60, 90, 120)],
        "Cohesion-wall inflection peak near d* ~ 45 um (Fig. 11a)": [f"mono_coh_d{d}_h150" for d in (20, 30, 45, 55, 70, 90)],
        "Non-cohesive control (gamma=0) monotonic & denser at d=30 um (Fig. 10c)": [f"mono_dry_d{d}_h150" for d in (30, 50, 80)] + ["mono_coh_d30_h150"],
    }
    present = {g["name"] for g in gates}
    for name, cids in expected.items():
        if name not in present:
            missing = [c for c in cids if c not in results]
            extra = ""
            if name.startswith("Non-cohesive") and all(c in results for c in dry_cids):
                dr = [results[c]["packing_density_pct"] for c in dry_cids]
                extra = f"; dry d=30/50/80 alone: {dr[0]:.1f}/{dr[1]:.1f}/{dr[2]:.1f}% (not scored)"
            add_gate(name, None, f"missing cases: {', '.join(missing) if missing else 'insufficient'}{extra}",
                     "requires all listed cases", verdict="WITHHELD")

    scored = [g for g in gates if g["verdict"] in ("PASS", "FAIL", "WITHHELD")]
    n_pass = sum(1 for g in scored if g["verdict"] == "PASS")
    return {
        "n_cases_completed": len(results),
        "n_gates_passed": n_pass,
        "n_gates_total": len(scored),
        "overall": "PASS" if scored and n_pass == len(scored) else "FAIL",
        "gates": gates,
    }


def write_summary_tables(results: dict[str, dict[str, Any]], validation: dict[str, Any]) -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = DATA_DIR / "sweep_results.csv"
    fields = [
        "case_id", "group", "sample", "layer_gap_um", "blade_speed_mm_s", "gamma",
        "d_mean_um", "packing_density_pct", "packing_density_clipped_pct",
        "enclosure_mean_pct", "enclosure_std_pct", "enclosure_cv",
        "enclosure_min_pct", "enclosure_max_pct",
        "surface_z_mean_um", "surface_rq_um", "void_area_fraction",
        "nmfr_mean", "n_particles_total", "n_particles_roi", "n_pile_remaining",
        "max_overlap_ratio", "particles_retained_pct",
        "toe_x_mm", "roi_x_low_mm", "roi_x_high_mm", "n_in_roi_at_blade_start", "roi_clamped",
    ]
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for cid in sorted(results.keys()):
            w.writerow(results[cid])

    (DATA_DIR / "validation_summary.json").write_text(json.dumps(validation, indent=2) + "\n")
    # *.csv is git-ignored repo-wide; keep a JSON copy of the per-case table.
    rows = [{k: results[cid].get(k) for k in fields} for cid in sorted(results.keys())]
    (DATA_DIR / "sweep_results.json").write_text(json.dumps(rows, indent=2) + "\n")


def generate_plots(results: dict[str, dict[str, Any]]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Plot 1: Group I (Fig. 6a) & Group II (Fig. 6b) packing density
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=160)
    panel_specs = [
        (axes[0], "Group I (Wall-Effect Regime, d = 53–96 µm)", ["Sa-1", "Sa-2", "Sa-3"], [180, 140, 100], "g1", CHEN_FIG6A),
        (axes[1], "Group II (Cohesion-Dominated Regime, d = 10–62 µm)", ["Sb-1", "Sb-2", "Sb-3"], [120, 90, 60], "g2", CHEN_FIG6B),
    ]
    colors = ["#2563eb", "#dc2626", "#16a34a"]
    markers = ["o", "s", "^"]

    for ax, title, samples, heights, prefix, ref_map in panel_specs:
        x = np.arange(len(samples))
        bw = 0.24
        for idx, (h, col, mk) in enumerate(zip(heights, colors, markers)):
            offset = (idx - 1) * bw
            exp_vals = [ref_map[(s, h)][0] for s in samples]
            dem_vals = [ref_map[(s, h)][1] for s in samples]
            dirt_vals, yerr_lo, yerr_hi = [], [], []
            for s in samples:
                cid = f"{prefix}_{s.lower().replace('-', '')}_h{h}"
                if cid in results:
                    r = results[cid]
                    v = r["packing_density_pct"]
                    dirt_vals.append(v)
                    yerr_lo.append(max(0.0, v - r["enclosure_min_pct"]))
                    yerr_hi.append(max(0.0, r["enclosure_max_pct"] - v))
                else:
                    dirt_vals.append(np.nan)
                    yerr_lo.append(0.0)
                    yerr_hi.append(0.0)

            ax.bar(x + offset, exp_vals, width=bw * 0.92, color=col, alpha=0.35, edgecolor=col, linewidth=1.0,
                   label=f"Chen Exp (H={h} µm)")
            ax.scatter(x + offset - 0.04, dem_vals, marker=mk, s=48, facecolors="none", edgecolors="black",
                       linewidths=1.4, zorder=4, label=f"Chen DEM (H={h} µm)" if idx == 0 else None)
            ax.errorbar(x + offset + 0.04, dirt_vals, yerr=[yerr_lo, yerr_hi], fmt=mk, color="black",
                        markersize=6, capsize=2.5, elinewidth=1.0, zorder=5,
                        label=f"DIRT DEM (H={h} µm)" if idx == 0 else None)

        ax.set_xticks(x)
        ax.set_xticklabels(samples, fontsize=11)
        ax.set_ylabel("Relative Packing Density $\\rho_w$ (%)", fontsize=11)
        ax.set_ylim(0, 56)
        ax.set_title(title, fontsize=11.5, fontweight="bold")
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=8, ncol=2, loc="upper right" if prefix == "g1" else "upper left")

    fig.suptitle("Chen et al. (2019) Fig. 6 Replication: AISI 316L Powder Layer Packing Density (V = 100 mm/s)", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "packing_density_groups.png")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Plot 2: Cohesion vs Wall-Effect Inflection (Fig. 11a & Fig. 10c)
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.8, 5.0), dpi=160)
    ref_d = sorted(CHEN_FIG11A.keys())
    ref_q = [CHEN_FIG11A[d][0] for d in ref_d]
    ax.plot(ref_d, ref_q, "k--s", markersize=5.5, linewidth=1.3, alpha=0.8, label="Chen (2019) Fig. 11a DEM ($\\bar{Q}$, $\\gamma=0.097$ mJ/m$^2$)")

    coh_d, coh_rho, coh_err = [], [], []
    for d in [20, 30, 45, 55, 70, 90]:
        cid = f"mono_coh_d{d}_h150"
        if cid in results:
            coh_d.append(d)
            coh_rho.append(results[cid]["packing_density_pct"])
            coh_err.append(results[cid]["enclosure_std_pct"])
    if coh_d:
        ax.errorbar(coh_d, coh_rho, yerr=coh_err, fmt="-o", color="#dc2626", linewidth=2.0, markersize=7,
                    capsize=3, label="DIRT DEM ($\\gamma=0.097$ mJ/m$^2$, jkr_full)")

    dry_d, dry_rho, dry_err = [], [], []
    for d in [30, 50, 80]:
        cid = f"mono_dry_d{d}_h150"
        if cid in results:
            dry_d.append(d)
            dry_rho.append(results[cid]["packing_density_pct"])
            dry_err.append(results[cid]["enclosure_std_pct"])
    if dry_d:
        ax.errorbar(dry_d, dry_rho, yerr=dry_err, fmt="-^", color="#2563eb", linewidth=1.8, markersize=7,
                    capsize=3, label="DIRT DEM dry control ($\\gamma=0$)")

    ref_dry_d = sorted(CHEN_FIG10C_H150.keys())
    ref_dry_q = [CHEN_FIG10C_H150[d] for d in ref_dry_d]
    ax.plot(ref_dry_d, ref_dry_q, ":", color="#2563eb", marker="^", markersize=5.5, alpha=0.65,
            label="Chen (2019) Fig. 10c DEM ($\\gamma=0$, H=150 µm)")

    ax.axvline(45.0, color="gray", linestyle=":", linewidth=1.2)
    ax.text(46.2, 16.5, "Chen optimal $d^* \\approx 45$ µm", fontsize=9.5, color="#374151")
    ax.set_xlabel("Mono-size Particle Diameter $d$ (µm)", fontsize=11)
    ax.set_ylabel("Relative Packing Density $\\rho_w$ / $\\bar{Q}$ (%)", fontsize=11)
    ax.set_title("Competition Between JKR Cohesion and Wall Effect (H = 150 µm, V = 100 mm/s)", fontsize=11.5, fontweight="bold")
    ax.set_xlim(5, 98)
    ax.set_ylim(0, 68)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "cohesion_inflection.png")
    plt.close(fig)

    # ------------------------------------------------------------------
    # Plot 3: Recoater Speed Sweep & Axial Spatial Uniformity (Fig. 5b)
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.8), dpi=160)

    # Left: speed sweep
    ax0 = axes[0]
    spd_pairs = [(50, "speed_sa2_h140_v50"), (100, "g1_sa2_h140"), (150, "speed_sa2_h140_v150"), (200, "speed_sa2_h140_v200")]
    vs, rhos, rqs, errs = [], [], [], []
    for v_s, cid in spd_pairs:
        if cid in results:
            vs.append(v_s)
            rhos.append(results[cid]["packing_density_pct"])
            errs.append(results[cid]["enclosure_std_pct"])
            rqs.append(results[cid]["surface_rq_um"])
    if vs:
        ax0.errorbar(vs, rhos, yerr=errs, fmt="-o", color="#2563eb", linewidth=2.0, markersize=7, capsize=3, label="$\\rho_w$ (%)")
        ax0.set_xlabel("Recoater Blade Speed $V$ (mm/s)", fontsize=11)
        ax0.set_ylabel("Relative Packing Density $\\rho_w$ (%)", color="#2563eb", fontsize=11)
        ax0.tick_params(axis="y", labelcolor="#2563eb")
        ax0.grid(alpha=0.3)
        ax0b = ax0.twinx()
        ax0b.plot(vs, rqs, "--s", color="#dc2626", linewidth=1.8, markersize=6.5, label="Surface $R_q$ (µm)")
        ax0b.set_ylabel("Surface RMS Roughness $R_q$ (µm)", color="#dc2626", fontsize=11)
        ax0b.tick_params(axis="y", labelcolor="#dc2626")
        ax0.set_title("Recoater Speed Sweep (Sa-2, H = 140 µm)", fontsize=11.5, fontweight="bold")
        lines1, labels1 = ax0.get_legend_handles_labels()
        lines2, labels2 = ax0b.get_legend_handles_labels()
        ax0.legend(lines1 + lines2, labels1 + labels2, fontsize=9, loc="upper right")

    # Right: axial enclosure uniformity (cf. Fig. 5b)
    ax1 = axes[1]
    for cid, lbl, col in [
        ("g1_sa1_h140", "Sa-1, H=140 µm", "#2563eb"),
        ("g1_sa2_h140", "Sa-2, H=140 µm", "#dc2626"),
        ("g2_sb3_h90", "Sb-3, H=90 µm", "#16a34a"),
    ]:
        epath = CASES_DIR / cid / "out" / "enclosures.csv"
        if epath.exists():
            xs, ys = [], []
            with epath.open() as f:
                for row in csv.DictReader(f):
                    xs.append(float(row["x_center_mm"]))
                    ys.append(float(row["rho_e_pct"]))
            if xs:
                x0 = xs[0]
                xs_rel = [v - x0 for v in xs]
                ax1.plot(xs_rel, ys, "-o", color=col, linewidth=1.6, markersize=5.5, label=lbl)
    ax1.set_xlabel("Axial Position Along Measurement ROI, $x - x_0$ (mm)", fontsize=11)
    ax1.set_ylabel("Local Enclosure Packing Density $\\rho_e$ (%)", fontsize=11)
    ax1.set_title("Axial Packing Uniformity Across 10 Enclosures (cf. Fig. 5b)", fontsize=11.5, fontweight="bold")
    ax1.grid(alpha=0.3)
    ax1.legend(fontsize=9)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "recoater_speed_and_uniformity.png")
    plt.close(fig)


SENS_DIR = BENCH_DIR / "sensitivity"
SENS_FIELDS = [
    "packing_density_pct", "enclosure_cv", "n_particles_total", "n_particles_roi",
    "n_pile_remaining", "toe_x_mm", "roi_x_low_mm", "n_in_roi_at_blade_start", "roi_clamped",
]


def summarize_sensitivity() -> list[dict[str, Any]]:
    """Ungated sensitivity runs in sensitivity/<id>/ (configs that depart from
    Chen 2019 on purpose, e.g. added rolling resistance). Written to
    results/sensitivity.json; the committed copy is kept when outputs are absent."""
    rows = []
    for spath in sorted(SENS_DIR.glob("*/out/summary.json")):
        d = json.loads(spath.read_text())
        row = {"case_id": spath.parent.parent.name}
        row.update({k: d[k] for k in SENS_FIELDS if k in d})
        rows.append(row)
    out = DATA_DIR / "sensitivity.json"
    if rows:
        DATA_DIR.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(rows, indent=2) + "\n")
    elif out.exists():
        rows = json.loads(out.read_text())
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description="Chen et al. (2019) LPBF powder-spreading benchmark driver.")
    parser.add_argument("--generate-only", action="store_true", help="Generate all case TOMLs and exit.")
    parser.add_argument("--run", action="store_true", help="Run simulations locally.")
    parser.add_argument("--plot-only", action="store_true", help="Validate existing outputs and regenerate plots.")
    parser.add_argument("--cases", nargs="*", help="Optional subset of case IDs to generate/run.")
    parser.add_argument("--binary", default=str(REPO_ROOT / "target/release/examples/bench_chen2019_lpbf_powder_spreading"))
    args = parser.parse_args()

    cases = all_cases()
    if args.cases:
        selected = set(args.cases)
        cases = [c for c in cases if c["case_id"] in selected]

    if not args.plot_only:
        for spec in cases:
            write_case_toml(spec)
        print(f"Generated {len(cases)} case configs in {CASES_DIR}")
        if args.generate_only:
            for spec in cases:
                print(f"  {spec['case_id']:24s}  N={spec['n_particles']:5d}  dt={spec['dt']:.2e}  steps={spec['steps_settle']+spec['steps_spread']+spec['steps_relax']:7d}")
            return 0

    if args.run:
        for spec in cases:
            cfg_path = CASES_DIR / spec["case_id"] / "config.toml"
            print(f"\n=== Running {spec['case_id']} ===")
            res = subprocess.run([args.binary, str(cfg_path)], cwd=REPO_ROOT)
            if res.returncode != 0:
                print(f"ERROR: case {spec['case_id']} exited with {res.returncode}", file=sys.stderr)
                return res.returncode

    all_c = all_cases()
    results = load_results(all_c)
    validation = evaluate_gates(results)
    write_summary_tables(results, validation)
    if results:
        generate_plots(results)

    sens = summarize_sensitivity()
    if sens:
        print("\n=== Sensitivity (NOT Chen's model; not gated) ===")
        for r in sens:
            print(f"  {r['case_id']}: " + ", ".join(f"{k}={r[k]}" for k in SENS_FIELDS if k in r))

    print(f"\n=== Validation Summary ({validation['n_cases_completed']}/{len(all_c)} cases) ===")
    for g in validation["gates"]:
        print(f"  [{g['verdict']}] {g['name']}: {g['measured']} (gate: {g['criterion']})")
    print(f"OVERALL: {validation['overall']} ({validation['n_gates_passed']}/{validation['n_gates_total']} gates)")
    return 0 if validation["overall"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
