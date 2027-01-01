#!/usr/bin/env python3
"""
bench_mankoc_silo — 1:1 replication of Mankoc et al. (2007), Granular Matter
9(6):407-414 (arXiv:0707.4550): flat-bottom silo discharge and Beverloo/Mankoc
scaling across orifice ratios R = D0 / dp = 1.5..100.

Usage:
  python3 examples/bench_mankoc_silo/sweep.py           # bounded smoke gate
  python3 examples/bench_mankoc_silo/sweep.py smoke     # same as no-arg
  python3 examples/bench_mankoc_silo/sweep.py full      # full R=1.5..100 sweep
  python3 examples/bench_mankoc_silo/sweep.py generate  # write per-R configs + CSVs
  python3 examples/bench_mankoc_silo/sweep.py run [--cases 1.5,2.0,...]
  python3 examples/bench_mankoc_silo/sweep.py graph     # fit, validate, plot
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = Path(__file__).resolve().parent
SWEEP_DIR = BENCH_DIR / "sweep"
DATA_DIR = BENCH_DIR / "data"
PLOTS_DIR = BENCH_DIR / "plots"

# Physical grain & silo parameters (2D monolayer flat-bottom silo)
DP = 0.004          # grain diameter (m)
RP = 0.5 * DP       # grain radius (m)
RHO = 2500.0        # grain density (kg/m^3)
G = 9.81            # gravity (m/s^2)
DT = 2.0e-5         # timestep (s)
Z_FLOOR = 0.05      # flat-bottom floor z-height (m)
Y_PLANE = 0.5 * DP  # 2D monolayer y-plane (m)
SQRT_G_OVER_DP = math.sqrt(G / DP)  # 49.522722... s^-1

# Mankoc et al. (2007) Fig. 7 published 2D fit (steel beads, dp=1.00 mm):
#   W_b = 108 * (1 - 0.5 * exp(-0.23 * (R - 1))) * (R - 1)^(3/2)
# Dimensionless form W_b^* = W_b / sqrt(g / dp):
MANKOC_2D_C_STAR = 108.0 / math.sqrt(9.81 / 0.001)  # 1.090409...
MANKOC_2D_B = 0.23

# Full 13-point orifice ratio ladder spanning D0/dp = 1.5..100
FULL_RATIOS = [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 25.0, 50.0, 100.0]
SMOKE_RATIOS = [3.0, 6.0, 12.0, 20.0]

# Quantitative validation gates (full sweep)
ASYMP_EXP_TARGET = 1.50
ASYMP_EXP_TOL = 0.15
ASYMP_R2_MIN = 0.99
MANKOC_LOG_RMS_MAX = 0.15
MANKOC_C_STAR_REL_TOL = 0.30

# Smoke gate tolerances
SMOKE_EXP_TOL = 0.35
SMOKE_R2_MIN = 0.95


def case_name(r_ratio: float) -> str:
    if abs(r_ratio - round(r_ratio)) < 1e-9:
        return f"R{int(round(r_ratio)):03d}"
    return f"R{r_ratio:05.1f}".replace(".", "p")


def case_geometry(r_ratio: float, smoke: bool = False) -> dict:
    """Return silo dimensions and step counts satisfying Mankoc Section I criteria."""
    d0 = r_ratio * DP
    t_acc = math.sqrt(d0 / G)
    if smoke:
        l_diam = max(2.5 * r_ratio, 30.0)
        h_diam = max(40.0, 1.2 * l_diam)
        fill_steps = 4000
        # Ensure at least 2.8 * sqrt(D0/g) flowing time so the steady arch develops
        t_flow = max(0.24, 2.8 * t_acc)
        flow_steps = int(math.ceil(t_flow / DT / 500.0)) * 500
        sample_interval = 400
    else:
        # Mankoc Section I: L >= max(2.5 * D0, D0 + 30*dp, 50*dp)
        l_diam = max(2.5 * r_ratio, r_ratio + 30.0, 50.0)
        if r_ratio <= 25.0:
            h_diam = max(65.0, 1.2 * l_diam)
            fill_steps = 8000
        elif r_ratio <= 50.0:
            h_diam = 150.0
            fill_steps = 6000
        else:
            h_diam = 260.0
            fill_steps = 4000

        if r_ratio <= 1.5:
            t_flow = 1.20
            sample_interval = 500
        elif r_ratio <= 2.0:
            t_flow = 1.00
            sample_interval = 500
        elif r_ratio <= 3.0:
            t_flow = 0.80
            sample_interval = 500
        elif r_ratio <= 4.0:
            t_flow = 0.60
            sample_interval = 500
        elif r_ratio <= 10.0:
            t_flow = max(0.40, 3.0 * t_acc)
            sample_interval = 400
        elif r_ratio <= 25.0:
            t_flow = max(0.36, 3.0 * t_acc)
            sample_interval = 300
        elif r_ratio <= 50.0:
            t_flow = max(0.45, 2.8 * t_acc)
            sample_interval = 250
        else:
            t_flow = max(0.55, 2.7 * t_acc)
            sample_interval = 250
        flow_steps = int(math.ceil(t_flow / DT / 500.0)) * 500

    silo_w = l_diam * DP
    bed_h = h_diam * DP
    z_high = Z_FLOOR + bed_h + 25.0 * DP
    unjam_stall_steps = 2500 if (r_ratio < 5.0 and not smoke) else 0
    return {
        "r_ratio": r_ratio,
        "d0": d0,
        "silo_w": silo_w,
        "bed_h": bed_h,
        "z_high": z_high,
        "fill_steps": fill_steps,
        "flow_steps": flow_steps,
        "sample_interval": sample_interval,
        "unjam_stall_steps": unjam_stall_steps,
        "recirculate": r_ratio <= 25.0,
    }


def write_particles_csv(csv_path: Path, geom: dict, seed: int = 42) -> tuple[int, int]:
    """Write rough flat-bottom floor grains (tags 1..=n_fixed) + jittered hex-lattice grains."""
    rng = random.Random(seed)
    silo_w = geom["silo_w"]
    d0 = geom["d0"]
    bed_h = geom["bed_h"]
    xc = 0.5 * silo_w
    x_left = xc - 0.5 * d0
    x_right = xc + 0.5 * d0

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    rows: list[tuple[float, float, float]] = []

    # Fixed flat-bottom floor grains centered at z = Z_FLOOR (Mankoc Section II.C).
    # Innermost left grain centered at x_left - 0.5*dp (inner edge at x_left),
    # innermost right grain centered at x_right + 0.5*dp (inner edge at x_right),
    # so the clear opening at z = Z_FLOOR is exact D0 = x_right - x_left.
    x = x_left - 0.5 * DP
    while x >= 0.45 * DP:
        rows.append((x, Y_PLANE, Z_FLOOR))
        x -= DP
    x = x_right + 0.5 * DP
    while x <= silo_w - 0.45 * DP:
        rows.append((x, Y_PLANE, Z_FLOOR))
        x += DP
    n_fixed = len(rows)

    # Jittered hexagonal lattice starting above the floor grains (z >= Z_FLOOR + 1.15*dp)
    dx = 1.06 * DP
    dz = 0.94 * DP
    jitter = 0.02 * DP
    x_min = 0.65 * DP
    x_max = silo_w - 0.65 * DP
    z = Z_FLOOR + 1.15 * DP
    z_max = Z_FLOOR + 1.15 * DP + bed_h
    row_idx = 0
    while z <= z_max:
        x_offset = 0.5 * dx if (row_idx % 2 == 1) else 0.0
        x = x_min + x_offset
        while x <= x_max:
            jx = rng.uniform(-jitter, jitter)
            jz = rng.uniform(-jitter, jitter)
            px = min(max(x + jx, 0.55 * DP), silo_w - 0.55 * DP)
            pz = max(z + jz, Z_FLOOR + 1.08 * DP)
            rows.append((px, Y_PLANE, pz))
            x += dx
        z += dz
        row_idx += 1

    with csv_path.open("w", newline="") as f:
        f.write("x,y,z,radius\n")
        for px, py, pz in rows:
            f.write(f"{px:.8f},{py:.8f},{pz:.8f},{RP:.6f}\n")
    return n_fixed, len(rows) - n_fixed


def write_case_config(case_dir: Path, particles_csv: Path, geom: dict, n_fixed: int) -> Path:
    silo_w = geom["silo_w"]
    d0 = geom["d0"]
    xc = 0.5 * silo_w
    x_l_edge = xc - 0.5 * d0
    x_r_edge = xc + 0.5 * d0
    orifice_z = Z_FLOOR
    recirculate_z = Z_FLOOR - 3.0 * DP
    recirc_str = "true" if geom["recirculate"] else "false"

    rel_csv = os.path.relpath(particles_csv, ROOT)
    rel_out = os.path.relpath(case_dir, ROOT)

    toml_text = f"""# Auto-generated Mankoc (2007) flat-bottom silo case: R = D0/dp = {geom['r_ratio']}
wall_model_fallback = true

[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = {silo_w:.6f}
y_low = 0.0
y_high = {DP:.6f}
z_low = 0.0
z_high = {geom['z_high']:.6f}
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.2
bin_size = {2.25 * DP:.6f}

[gravity]
gz = {-G:.4f}

[dem]
contact_model = "hertz"
rolling_model = "type_c"

[[dem.materials]]
name = "grain"
youngs_mod = 5.0e7
poisson_ratio = 0.3
restitution = 0.5
friction = 0.5
rolling_friction = 0.02
rolling_damping = 0.3

[[particles.insert]]
source = "file"
file = "{rel_csv}"
format = "csv"
material = "grain"
radius = {RP:.6f}
density = {RHO:.1f}
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[[wall]]
point_x = 0.0
normal_x = 1.0
material = "grain"

[[wall]]
point_x = {silo_w:.6f}
normal_x = -1.0
material = "grain"

[[wall]]
point_z = {Z_FLOOR:.6f}
normal_z = 1.0
material = "grain"
bound_x_low = 0.0
bound_x_high = {x_l_edge - 0.5 * DP:.6f}

[[wall]]
point_z = {Z_FLOOR:.6f}
normal_z = 1.0
material = "grain"
bound_x_low = {x_r_edge + 0.5 * DP:.6f}
bound_x_high = {silo_w:.6f}

[[wall]]
point_z = {Z_FLOOR + 0.5 * DP:.6f}
normal_z = 1.0
material = "grain"
name = "blocker"
bound_x_low = {x_l_edge - 0.5 * DP:.6f}
bound_x_high = {x_r_edge + 0.5 * DP:.6f}

[mankoc_silo]
orifice_z = {orifice_z:.6f}
recirculate_z = {recirculate_z:.6f}
recirculate = {recirc_str}
silo_width = {silo_w:.6f}
orifice_width = {d0:.6f}
dp = {DP:.6f}
z_floor = {Z_FLOOR:.6f}
y_plane = {Y_PLANE:.6f}
sample_interval = {geom['sample_interval']}
unjam_stall_steps = {geom['unjam_stall_steps']}
unjam_vz = 0.35
n_fixed_floor = {n_fixed}

[output]
dir = "{rel_out}"

[[run]]
name = "filling"
steps = {geom['fill_steps']}
thermo = 5000
dt = {DT:.6e}

[[run]]
name = "flowing"
steps = {geom['flow_steps']}
thermo = 5000
dt = {DT:.6e}
"""
    cfg_path = case_dir / "config.toml"
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    cfg_path.write_text(toml_text)
    return cfg_path


def generate_cases(ratios: list[float], smoke: bool = False) -> list[dict]:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    # Also regenerate default particles CSV for standalone config.toml (R = 10)
    default_csv = DATA_DIR / "particles_default.csv"
    write_particles_csv(default_csv, case_geometry(10.0, smoke=False), seed=10)

    specs = []
    for idx, r in enumerate(ratios):
        geom = case_geometry(r, smoke=smoke)
        cname = case_name(r)
        cdir = SWEEP_DIR / ("smoke_" + cname if smoke else cname)
        pcsv = cdir / "particles.csv"
        n_fixed, n_grains = write_particles_csv(pcsv, geom, seed=100 + idx)
        cfg = write_case_config(cdir, pcsv, geom, n_fixed)
        geom["case_name"] = cname
        geom["case_dir"] = cdir
        geom["config_path"] = cfg
        geom["n_grains"] = n_grains
        specs.append(geom)
    return specs


def build_release_binary() -> Path:
    bin_path = ROOT / "target" / "release" / "examples" / "bench_mankoc_silo"
    cmd = [
        "cargo",
        "build",
        "--release",
        "--example",
        "bench_mankoc_silo",
        "--no-default-features",
        "--features",
        "precision-double",
    ]
    print("Building:", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)
    return bin_path


def run_cases(specs: list[dict], smoke: bool = False, skip_build: bool = False) -> None:
    bin_path = (
        ROOT / "target" / "release" / "examples" / "bench_mankoc_silo"
        if skip_build
        else build_release_binary()
    )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    for spec in specs:
        cname = spec["case_name"]
        cfg = spec["config_path"]
        print(
            f"=== Running {cname} (R={spec['r_ratio']}, N={spec['n_grains']}, "
            f"fill={spec['fill_steps']}, flow={spec['flow_steps']}) ===",
            flush=True,
        )
        subprocess.run([str(bin_path), str(cfg)], cwd=ROOT, check=True)
        src_csv = spec["case_dir"] / "data" / "mankoc_silo_results.csv"
        prefix = "smoke_curve_" if smoke else "curve_"
        dst_csv = DATA_DIR / f"{prefix}{cname}.csv"
        shutil.copy2(src_csv, dst_csv)
        print(f"  saved -> {dst_csv}", flush=True)


def fit_discharge_rate(curve_csv: Path, r_ratio: float) -> dict:
    """Fit steady-state (or avalanche-active) bead flow rate W_b (beads/s)."""
    times, active_times, counts, masses, jams = [], [], [], [], []
    with curve_csv.open() as f:
        reader = csv.DictReader(f)
        for row in reader:
            times.append(float(row["time"]))
            active_times.append(float(row["active_time"]))
            counts.append(int(row["count"]))
            masses.append(float(row["mass"]))
            jams.append(int(row["jams"]))

    if len(times) < 3 or counts[-1] == 0:
        return {
            "R": r_ratio,
            "W_b": 0.0,
            "W_b_star": 0.0,
            "W_b_r2": 0.0,
            "total_count": counts[-1] if counts else 0,
            "total_time": times[-1] if times else 0.0,
            "active_time": active_times[-1] if active_times else 0.0,
            "jams": jams[-1] if jams else 0,
        }

    # Use active_time (excludes jammed stall intervals, matching Mankoc Section II.A-B).
    # Skip the physical free-fall arch startup transient t_skip = 1.2 * sqrt(D0 / g).
    t_arr = active_times
    c_arr = [float(c) for c in counts]
    n = len(t_arr)
    t_acc = math.sqrt((r_ratio * DP) / G)
    t_skip = min(max(0.05, 1.2 * t_acc), 0.55 * t_arr[-1])
    i0 = 1
    while i0 < n - 2 and t_arr[i0] < t_skip:
        i0 += 1
    i1 = n

    xs = t_arr[i0:i1]
    ys = c_arr[i0:i1]
    if len(xs) < 2 or (max(xs) - min(xs)) <= 1e-9:
        slope = c_arr[-1] / max(t_arr[-1], 1e-9)
        r2 = 0.0
    else:
        mx = sum(xs) / len(xs)
        my = sum(ys) / len(ys)
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        syy = sum((y - my) ** 2 for y in ys)
        slope = sxy / sxx if sxx > 0 else 0.0
        r2 = (sxy * sxy) / (sxx * syy) if (sxx > 0 and syy > 0) else 1.0

    # If small-R jammed heavily and steady-window slope is noisy/non-positive, fall back
    # to total avalanche count / total active flow time (Mankoc Section II.A).
    if slope <= 0.0 and active_times[-1] > 0.0:
        slope = counts[-1] / active_times[-1]

    if total_count := (counts[-1] if counts else 0):
        pass
    regime = (
        "jam-dominated"
        if total_count < 15
        else ("avalanche" if (jams and jams[-1] > 0) else "continuous")
    )
    if regime == "jam-dominated" and times:
        slope = total_count / max(times[-1], 1e-9)
        r2 = 0.0

    return {
        "R": r_ratio,
        "W_b": slope,
        "W_b_star": slope / SQRT_G_OVER_DP,
        "W_b_r2": r2,
        "total_count": total_count,
        "total_time": times[-1],
        "active_time": active_times[-1],
        "jams": jams[-1],
        "regime": regime,
    }


def linear_fit(xs: list[float], ys: list[float]) -> tuple[float, float, float]:
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    m = sxy / sxx
    b = my - m * mx
    r2 = (sxy * sxy) / (sxx * syy) if (sxx > 0 and syy > 0) else 1.0
    return m, b, r2


def fit_mankoc_eq3(rs: list[float], w_stars: list[float]) -> tuple[float, float, float]:
    """Fit Mankoc et al. (2007) Eq. (3) following Section III.B:

    1. Determine the asymptotic prefactor C'_* from the large-R Beverloo k=1
       limit (R >= 50 when available, else the largest R point) so Delta -> 1
       as R -> inf by construction (Mankoc Fig. 3 & Fig. 5).
    2. Fit the exponential decay constant b > 0 in
       W_b^* = C'_* * (1 - 0.5 * exp(-b*(R-1))) * (R-1)^(3/2)
       by minimizing log-space RMS across all flowing R.
    """
    large = [w / ((r - 1.0) ** 1.5) for r, w in zip(rs, w_stars) if r >= 50.0]
    if not large:
        # Smoke mode fallback: anchor C'_* at the largest R point
        r_max = max(rs)
        large = [w / ((r - 1.0) ** 1.5) for r, w in zip(rs, w_stars) if r >= 0.9 * r_max]
    c_asymp = math.exp(sum(math.log(x) for x in large) / len(large))

    def eval_b(b_val: float) -> float:
        errs = []
        for r, w in zip(rs, w_stars):
            pred = c_asymp * (1.0 - 0.5 * math.exp(-b_val * (r - 1.0))) * ((r - 1.0) ** 1.5)
            errs.append(math.log(w / pred))
        return math.sqrt(sum(e * e for e in errs) / len(errs))

    best_b, best_rms = 0.2, 1e9
    for i in range(1, 1500):
        b_try = 0.002 * i
        rms = eval_b(b_try)
        if rms < best_rms:
            best_b, best_rms = b_try, rms

    lo = max(1e-4, best_b - 0.005)
    hi = best_b + 0.005
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(40):
        m1 = hi - phi * (hi - lo)
        m2 = lo + phi * (hi - lo)
        if eval_b(m1) < eval_b(m2):
            hi = m2
        else:
            lo = m1
    best_b = 0.5 * (lo + hi)
    best_rms = eval_b(best_b)
    return c_asymp, best_b, best_rms


def fit_beverloo_k1_asymp(rs: list[float], w_stars: list[float], c_asymp: float) -> float:
    """Log-space RMS of large-R Beverloo k=1 (Mankoc Fig. 3): W_b^* = C'_* * (R-1)^(3/2)."""
    errs = [math.log(w / (c_asymp * ((r - 1.0) ** 1.5))) for r, w in zip(rs, w_stars)]
    return math.sqrt(sum(e * e for e in errs) / len(errs))


def fit_beverloo_k1(rs: list[float], w_stars: list[float]) -> tuple[float, float]:
    """Fit Beverloo with k=1: W_b^* = C_1 * (R - 1)^(3/2) in log-space."""
    log_ratios = [math.log(w / ((r - 1.0) ** 1.5)) for r, w in zip(rs, w_stars)]
    log_c = sum(log_ratios) / len(log_ratios)
    rms = math.sqrt(sum((lr - log_c) ** 2 for lr in log_ratios) / len(log_ratios))
    return math.exp(log_c), rms


def fit_beverloo_free_k(rs: list[float], w_stars: list[float]) -> tuple[float, float, float]:
    """Fit Beverloo with free k in [0.5, min(rs)-0.05]: W_b^* = C_k * (R - k)^(3/2)."""
    k_max = min(rs) - 0.05
    best_k, best_c, best_rms = 1.0, 1.0, 1e9
    steps = 400
    for i in range(steps + 1):
        k_try = 0.5 + (k_max - 0.5) * i / steps
        log_ratios = [math.log(w / ((r - k_try) ** 1.5)) for r, w in zip(rs, w_stars)]
        log_c = sum(log_ratios) / len(log_ratios)
        rms = math.sqrt(sum((lr - log_c) ** 2 for lr in log_ratios) / len(log_ratios))
        if rms < best_rms:
            best_k, best_c, best_rms = k_try, math.exp(log_c), rms
    return best_c, best_k, best_rms


def analyze_and_plot(ratios: list[float], smoke: bool = False) -> bool:
    prefix = "smoke_curve_" if smoke else "curve_"
    rows = []
    for r in ratios:
        cname = case_name(r)
        cpath = DATA_DIR / f"{prefix}{cname}.csv"
        if not cpath.exists():
            print(f"MISSING: {cpath}", file=sys.stderr)
            continue
        rows.append(fit_discharge_rate(cpath, r))

    if len(rows) < 3:
        print("CHECKS FAILED: fewer than 3 completed cases", file=sys.stderr)
        return False

    # Write summary CSV
    summary_csv = DATA_DIR / ("smoke_sweep.csv" if smoke else "mankoc_sweep.csv")
    with summary_csv.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "R",
                "W_b",
                "W_b_star",
                "W_b_r2",
                "total_count",
                "total_time",
                "active_time",
                "jams",
                "regime",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)

    flowing = [row for row in rows if row["W_b_star"] > 0.0 and row.get("regime") != "jam-dominated"]
    rs = [row["R"] for row in flowing]
    ws = [row["W_b_star"] for row in flowing]

    # 1. Asymptotic Beverloo exponent
    asymp = [row for row in flowing if row["R"] >= (6.0 if smoke else 10.0)]
    if len(asymp) < 2:
        asymp = flowing
    exp_asymp, intercept_asymp, r2_asymp = linear_fit(
        [math.log(row["R"] - 1.0) for row in asymp],
        [math.log(row["W_b_star"]) for row in asymp],
    )

    # 2. Global fits across full range (Mankoc Section III.B)
    c_mankoc, b_mankoc, rms_mankoc = fit_mankoc_eq3(rs, ws)
    rms_bev1_asymp = fit_beverloo_k1_asymp(rs, ws, c_mankoc)
    c_bev1, rms_bev1 = fit_beverloo_k1(rs, ws)
    c_bevk, k_bevk, rms_bevk = fit_beverloo_free_k(rs, ws)

    # 3. Monotonicity check for R >= 2.5
    mono_rows = [row for row in flowing if row["R"] >= 2.5]
    monotone = all(
        mono_rows[i]["W_b_star"] < mono_rows[i + 1]["W_b_star"]
        for i in range(len(mono_rows) - 1)
    )

    # 4. Evaluate quantitative gates
    exp_tol = SMOKE_EXP_TOL if smoke else ASYMP_EXP_TOL
    r2_min = SMOKE_R2_MIN if smoke else ASYMP_R2_MIN
    c_star_rel_err = abs(c_mankoc - MANKOC_2D_C_STAR) / MANKOC_2D_C_STAR

    checks = {
        "monotone_R_ge_2p5": monotone,
        "asymptotic_exponent": abs(exp_asymp - ASYMP_EXP_TARGET) <= exp_tol,
        "asymptotic_r2": r2_asymp >= r2_min,
        "mankoc_log_rms": rms_mankoc <= (0.25 if smoke else MANKOC_LOG_RMS_MAX),
        "mankoc_beats_beverloo_k1_asymp": rms_mankoc < rms_bev1_asymp,
        "mankoc_c_star_band": c_star_rel_err <= (0.40 if smoke else MANKOC_C_STAR_REL_TOL),
        "mankoc_b_positive": b_mankoc > 0.0,
    }
    passed = all(checks.values())

    metrics = {
        "mode": "smoke" if smoke else "full",
        "n_cases": len(rows),
        "n_flowing": len(flowing),
        "R_min": min(rs),
        "R_max": max(rs),
        "asymptotic_exponent": exp_asymp,
        "asymptotic_r2": r2_asymp,
        "mankoc_C_star": c_mankoc,
        "mankoc_C_star_ref": MANKOC_2D_C_STAR,
        "mankoc_C_star_rel_err": c_star_rel_err,
        "mankoc_b": b_mankoc,
        "mankoc_b_ref": MANKOC_2D_B,
        "mankoc_log_rms": rms_mankoc,
        "beverloo_k1_asymp_log_rms": rms_bev1_asymp,
        "beverloo_k1_C_star": c_bev1,
        "beverloo_k1_log_rms": rms_bev1,
        "beverloo_free_k_C_star": c_bevk,
        "beverloo_free_k": k_bevk,
        "beverloo_free_k_log_rms": rms_bevk,
        "checks": checks,
        "passed": passed,
    }
    metrics_path = DATA_DIR / ("smoke_metrics.json" if smoke else "metrics.json")
    metrics_path.write_text(json.dumps(metrics, indent=2) + "\n")

    print("\n=== Mankoc et al. (2007) Flat-Bottom Silo Validation Summary ===")
    print(f"  Cases flowing: {len(flowing)}/{len(rows)} (R = {min(rs)} .. {max(rs)})")
    print(
        f"  Asymptotic Beverloo exponent: n = {exp_asymp:.4f} "
        f"(target {ASYMP_EXP_TARGET:.2f} +/- {exp_tol:.2f}), R^2 = {r2_asymp:.6f}"
    )
    print(
        f"  Mankoc Eq. (3) fit:  C'_* = {c_mankoc:.4f} (Mankoc 2D ref = {MANKOC_2D_C_STAR:.4f}, "
        f"rel err = {100*c_star_rel_err:.2f}%), b = {b_mankoc:.4f} (ref = {MANKOC_2D_B:.2f}), "
        f"log-RMS = {rms_mankoc:.4f}"
    )
    print(
        f"  Beverloo k=1 (asymp): C_* = {c_mankoc:.4f}, log-RMS = {rms_bev1_asymp:.4f}"
    )
    print(
        f"  Beverloo k=1 (global):C_* = {c_bev1:.4f}, log-RMS = {rms_bev1:.4f}"
    )
    print(
        f"  Beverloo free-k fit: C_*  = {c_bevk:.4f}, k = {k_bevk:.3f}, log-RMS = {rms_bevk:.4f}"
    )
    for name, ok in checks.items():
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    print("ALL CHECKS PASSED" if passed else "CHECKS FAILED")

    if not smoke:
        make_plots(rows, metrics)

    return passed


def make_plots(rows: list[dict], metrics: dict) -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except ImportError:
        print("matplotlib/numpy not available; skipping plots", file=sys.stderr)
        return

    PLOTS_DIR.mkdir(parents=True, exist_ok=True)
    flowing = [r for r in rows if r["W_b_star"] > 0.0 and r.get("regime") != "jam-dominated"]
    jammed = [r for r in rows if r["W_b_star"] > 0.0 and r.get("regime") == "jam-dominated"]
    rs = np.array([r["R"] for r in flowing], dtype=float)
    ws = np.array([r["W_b_star"] for r in flowing], dtype=float)

    r_grid = np.geomspace(1.3, 110.0, 400)
    c_m = metrics["mankoc_C_star"]
    b_m = metrics["mankoc_b"]
    c_b1 = metrics["beverloo_k1_C_star"]
    c_bk = metrics["beverloo_free_k_C_star"]
    k_bk = metrics["beverloo_free_k"]

    w_mankoc_fit = c_m * (1.0 - 0.5 * np.exp(-b_m * (r_grid - 1.0))) * (r_grid - 1.0) ** 1.5
    w_mankoc_ref = (
        MANKOC_2D_C_STAR
        * (1.0 - 0.5 * np.exp(-MANKOC_2D_B * (r_grid - 1.0)))
        * (r_grid - 1.0) ** 1.5
    )
    w_bev1 = c_b1 * (r_grid - 1.0) ** 1.5

    # ── Plot 1: Dimensionless flow rate W_b^* vs R (Mankoc Fig. 7 analog) ──
    fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=160)
    ax.loglog(
        r_grid,
        w_mankoc_ref,
        "--",
        color="#2ca02c",
        lw=1.8,
        label=f"Mankoc (2007) 2D ref: C'_*={MANKOC_2D_C_STAR:.2f}, b={MANKOC_2D_B:.2f}",
    )
    ax.loglog(
        r_grid,
        w_mankoc_fit,
        "-",
        color="#1f77b4",
        lw=2.0,
        label=f"DIRT Mankoc Eq. (3) fit: C'_*={c_m:.2f}, b={b_m:.3f} (RMS={metrics['mankoc_log_rms']:.3f})",
    )
    ax.loglog(
        r_grid,
        w_bev1,
        ":",
        color="#d62728",
        lw=1.6,
        label=f"Beverloo k=1 fit: C_*={c_b1:.2f} (RMS={metrics['beverloo_k1_log_rms']:.3f})",
    )
    ax.loglog(
        rs,
        ws,
        "o",
        color="#111111",
        ms=6,
        mfc="#1f77b4",
        label="DIRT 2D flat-bottom silo (resolved flow)",
    )
    if jammed:
        ax.loglog(
            [r["R"] for r in jammed],
            [r["W_b_star"] for r in jammed],
            "o",
            color="#d62728",
            ms=6,
            mfc="none",
            mew=1.5,
            label="DIRT jam-dominated (N < 15, excluded from fit)",
        )
    ax.axvline(5.0, color="#888888", ls="-.", lw=1.0, alpha=0.7)
    ax.text(5.3, ws.min() * 1.4, "Rc ≈ 5 (jamming onset)", fontsize=8.5, color="#555555")
    ax.set_xlabel(r"Orifice ratio $R = D_0 / d_p$")
    ax.set_ylabel(r"Dimensionless discharge rate $W_b^* = W_b / \sqrt{g / d_p}$")
    ax.set_title("Mankoc et al. (2007) 2D Flat-Bottom Silo Discharge (R = 1.5..100)")
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(fontsize=8.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "mankoc_flow_rate.png")
    plt.close(fig)

    # ── Plot 2: Delta(R) and log-residuals (Mankoc Figs. 5 & 10 analog) ──
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=160)

    # Panel (a): Delta = W_m / (C'_* * (R-1)^(3/2)) vs R
    delta_meas = ws / (c_m * (rs - 1.0) ** 1.5)
    delta_fit = 1.0 - 0.5 * np.exp(-b_m * (r_grid - 1.0))
    delta_ref = 1.0 - 0.5 * np.exp(-MANKOC_2D_B * (r_grid - 1.0))
    ax1.semilogx(r_grid, delta_fit, "-", color="#1f77b4", lw=2.0, label=f"DIRT fit (b={b_m:.3f})")
    ax1.semilogx(r_grid, delta_ref, "--", color="#2ca02c", lw=1.6, label=f"Mankoc 2D (b={MANKOC_2D_B:.2f})")
    ax1.semilogx(rs, delta_meas, "o", color="#111111", mfc="#1f77b4", ms=5.5, label="DIRT measured")
    ax1.axhline(1.0, color="#888888", ls=":", lw=1.0)
    ax1.set_xlabel(r"$R = D_0 / d_p$")
    ax1.set_ylabel(r"$\Delta(R) = W_b^* / [C'_* (R - 1)^{3/2}]$")
    ax1.set_title(r"(a) Finite-orifice correction $\Delta(R)$")
    ax1.set_ylim(0.3, 1.2)
    ax1.grid(True, which="both", ls=":", alpha=0.5)
    ax1.legend(fontsize=8.5)

    # Panel (b): log-residuals ln(W_m / W_fit)
    res_mankoc = np.log(ws / (c_m * (1.0 - 0.5 * np.exp(-b_m * (rs - 1.0))) * (rs - 1.0) ** 1.5))
    res_bev1 = np.log(ws / (c_b1 * (rs - 1.0) ** 1.5))
    res_bevk = np.log(ws / (c_bk * (rs - k_bk) ** 1.5))
    ax2.semilogx(rs, res_bev1, "o--", color="#d62728", mfc="none", lw=1.2, ms=6, label=f"Beverloo k=1 (RMS={metrics['beverloo_k1_log_rms']:.3f})")
    ax2.semilogx(rs, res_bevk, "^:", color="#ff7f0e", mfc="none", lw=1.2, ms=5.5, label=f"Beverloo k={k_bk:.2f} (RMS={metrics['beverloo_free_k_log_rms']:.3f})")
    ax2.semilogx(rs, res_mankoc, "s-", color="#1f77b4", lw=1.8, ms=5.5, label=f"Mankoc Eq. (3) (RMS={metrics['mankoc_log_rms']:.3f})")
    ax2.axhspan(-MANKOC_LOG_RMS_MAX, MANKOC_LOG_RMS_MAX, color="#2ca02c", alpha=0.10, label=f"±{MANKOC_LOG_RMS_MAX:.2f} PASS band")
    ax2.axhline(0.0, color="#333333", lw=0.9)
    ax2.set_xlabel(r"$R = D_0 / d_p$")
    ax2.set_ylabel(r"$\ln(W_m / W_{\mathrm{fit}})$")
    ax2.set_title("(b) Fit residuals across R = 1.5..100")
    ax2.grid(True, which="both", ls=":", alpha=0.5)
    ax2.legend(fontsize=8.0)

    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "mankoc_delta_and_residuals.png")
    plt.close(fig)

    # ── Plot 3: Representative discharge curves N(t) (Mankoc Fig. 1 analog) ──
    rep_ratios = [2.5, 5.0, 10.0, 25.0, 50.0, 100.0]
    fig, ax = plt.subplots(figsize=(7.2, 4.8), dpi=160)
    for r in rep_ratios:
        cpath = DATA_DIR / f"curve_{case_name(r)}.csv"
        if not cpath.exists():
            continue
        ts, cs = [], []
        with cpath.open() as f:
            for row in csv.DictReader(f):
                ts.append(float(row["active_time"]))
                cs.append(int(row["count"]))
        if ts:
            ax.plot(ts, cs, lw=1.7, label=f"R = {r:g}")
    ax.set_xlabel("Active flowing time (s)")
    ax.set_ylabel("Cumulative discharged beads N")
    ax.set_title("Cumulative Flat-Bottom Silo Discharge Curves")
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "discharge_curves.png")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Mankoc et al. (2007) silo sweep")
    parser.add_argument(
        "mode",
        nargs="?",
        default="smoke",
        choices=["smoke", "full", "generate", "run", "graph"],
    )
    parser.add_argument(
        "--cases",
        type=str,
        default="",
        help="Comma-separated R ratios subset for 'run' mode",
    )
    parser.add_argument(
        "--skip-build",
        action="store_true",
        help="Skip cargo build --release before running cases",
    )
    args = parser.parse_args()

    if args.mode == "smoke":
        specs = generate_cases(SMOKE_RATIOS, smoke=True)
        run_cases(specs, smoke=True, skip_build=args.skip_build)
        ok = analyze_and_plot(SMOKE_RATIOS, smoke=True)
        return 0 if ok else 1

    if args.mode == "generate":
        specs = generate_cases(FULL_RATIOS, smoke=False)
        for s in specs:
            print(f"  {s['case_name']}: R={s['r_ratio']}, L={s['silo_w']/DP:.1f}dp, N={s['n_grains']}")
        return 0

    if args.mode == "run":
        ratios = (
            [float(x) for x in args.cases.split(",") if x.strip()]
            if args.cases
            else FULL_RATIOS
        )
        specs = generate_cases(ratios, smoke=False)
        run_cases(specs, smoke=False, skip_build=args.skip_build)
        return 0

    if args.mode == "graph":
        ok = analyze_and_plot(FULL_RATIOS, smoke=False)
        return 0 if ok else 1

    # full
    specs = generate_cases(FULL_RATIOS, smoke=False)
    run_cases(specs, smoke=False, skip_build=args.skip_build)
    ok = analyze_and_plot(FULL_RATIOS, smoke=False)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
