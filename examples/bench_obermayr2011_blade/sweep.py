#!/usr/bin/env python3
"""bench_obermayr2011_blade sweep driver.

Replicates the steel-ball blade draft-force benchmark of
Obermayr, Dressler, Vrettos & Eberhard (2011), J. Terramech. 48(5):347-358,
doi:10.1016/j.jterra.2011.08.003, with DIRT.

Stages (each is idempotent and writes under --out):

    python3 sweep.py bed  --w 100            # loose lattice -> gravity-settled bed
    python3 sweep.py cut  --w 100 --z 40     # blade cut on that bed -> blade_force.csv
    python3 sweep.py analyze                 # H0 fits, PASS/FAIL table, plots

`bed` and `cut` run the release binary given by --bin (default
target/release/examples/bench_obermayr2011_blade, override with
$OBERMAYR_BIN).  `analyze` needs only numpy + matplotlib and regenerates the
committed plots/ and results.csv from the committed out/*/blade_force.csv.

Every model constant below is taken from the paper; the section is cited
next to each.  Choices the paper does not pin down are marked ASSUMPTION
and listed in README.md.
"""
import argparse
import csv
import math
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent

# ── Paper constants (steel balls) ───────────────────────────────────────────
R = 1.75e-3              # Sec 2.4.1: steel ball radius r = 1.75 mm (uniform)
RHO_G = 7850.0           # Sec 2.4.1: grain density of steel balls
MU = 0.07                # Sec 3.2: calibrated local friction, steel balls
KAPPA = 7.0e3            # Sec 3.1.1: stiffness number kappa = E_hat/p
KN_OVER_KT = 1.2         # Eq. (17) with nu = 0.3
ZETA = 0.02              # Sec 2.2.1: damping ~2 % of critical
V_EXP = 0.010            # Sec 2.4: experimental blade speed 10 mm/s
RAKE_DEG = 90.0          # Sec 2.4: single vertical blade (alpha = 90 deg)
WIDTHS_MM = (50, 100, 200)    # Sec 2.4
DEPTHS_MM = (20, 40, 60)      # Sec 2.4
BOX_MM = 300.0           # Sec 2.4: 300 x 300 mm box

# ── Derived / ASSUMPTION constants ──────────────────────────────────────────
G = 9.81
# ASSUMPTION: typical pressure p for kappa = E_hat/p (Sec 3.2 step 1 asks for it
# but the paper does not print it): lithostatic pressure at z = 40 mm (mid of the
# depth range) with rho_b = 5020 kg/m^3 (Sec 3.3.1, McKyes input) -> ~2.0 kPa.
P_TYP = 5020.0 * G * 0.040
E_HAT = KAPPA * P_TYP                       # Eq. (19)
KN = 0.5 * math.pi * E_HAT * R              # Eq. (8), r_ij = r (monodisperse)
KT = KN / KN_OVER_KT                        # Eq. (17)
RESTITUTION = math.exp(-math.pi * ZETA / math.sqrt(1.0 - ZETA ** 2))
MASS = RHO_G * 4.0 / 3.0 * math.pi * R ** 3
# Eq. (20): dt = a r sqrt(rho_g/E_hat); a = 0.18 -> ~T_contact/20.
DT = 0.18 * R * math.sqrt(RHO_G / E_HAT)
# Eq. (26): I = v/10 sqrt(rho_g/p); the paper accepts I < 1.5e-2 (Sec 2.4.2).
I_TARGET = 1.0e-2   # we use the stricter 1e-2 of their ref. [33]
V_SIM = I_TARGET * 10.0 / math.sqrt(RHO_G / P_TYP)
# Geometry of the (half-)domain.  Symmetry: the blade centre-plane y = 0 is a
# frictionless wall; only y >= 0 is simulated and forces are doubled.
X_LEN = 0.210
BLADE_X0 = 0.030
TRAVEL = 0.060
LATERAL_MARGIN = 0.075   # ASSUMPTION: >= max cutting depth beyond blade edge
Z_SURF = 0.075           # bed height: z_max + 15 mm
BLADE_THICK = 0.004
BLADE_HEIGHT = 0.15
MU_BLADE = MU            # ASSUMPTION: soil-blade DEM friction = local mu


def half_width(w_mm):
    return min(BOX_MM / 2000.0, w_mm / 2000.0 + LATERAL_MARGIN)


def binary(args):
    return os.environ.get("OBERMAYR_BIN") or args.bin


def common_toml(ly, z_high, out_dir):
    return f"""
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = 0.0
x_high = {X_LEN}
y_low = -0.01
y_high = {ly}
z_low = -0.002
z_high = {z_high}
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.1
bin_size = {4.4 * R:.6e}

[gravity]
gz = -9.81

[dem]
contact_model = "hooke"

[[dem.materials]]
name = "steel"
youngs_mod = {E_HAT:.6e}
poisson_ratio = 0.3
restitution = {RESTITUTION:.6f}
friction = {MU}
kn = {KN:.6e}
kt = {KT:.6e}

# frictionless symmetry / box-wall material (Sec 2.3.1 uses frictionless walls)
[[dem.materials]]
name = "slip"
youngs_mod = {E_HAT:.6e}
poisson_ratio = 0.3
restitution = {RESTITUTION:.6f}
friction = 0.0
kn = {KN:.6e}
kt = {KT:.6e}

[[wall]]
point_z = 0.0
normal_z = 1.0
material = "steel"

[[wall]]
point_x = 0.0
normal_x = 1.0
material = "slip"

[[wall]]
point_x = {X_LEN}
normal_x = -1.0
material = "slip"

[[wall]]
point_y = 0.0
normal_y = 1.0
material = "slip"
name = "symmetry"

[[wall]]
point_y = {ly - 0.001}
normal_y = -1.0
material = "slip"

[output]
dir = "{out_dir}"
"""


def write_loose_lattice(path, ly, seed=1):
    """Simple-cubic lattice with 2.3r spacing and small jitter, tall enough that
    the settled bed exceeds Z_SURF."""
    import random
    rnd = random.Random(seed)
    a = 2.3 * R
    nx = int((X_LEN - 2 * R) / a)
    ny = int((ly - 0.001 - 2 * R) / a)
    # 0.70 > the ~0.62-0.64 random packing a gravity-poured bed reaches, so the
    # settled bed always overfills Z_SURF and is then trimmed flat by the binary.
    target_n = int(0.70 * X_LEN * (ly - 0.001) * (Z_SURF + 2 * R) / (4 / 3 * math.pi * R ** 3))
    nz = math.ceil(target_n / (nx * ny))
    with open(path, "w") as f:
        f.write("x,y,z,radius\n")
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    x = R * 1.05 + a * i + rnd.uniform(-0.1, 0.1) * R
                    y = R * 1.05 + a * j + rnd.uniform(-0.1, 0.1) * R
                    z = R * 1.05 + a * k
                    f.write(f"{x:.7e},{y:.7e},{z:.7e},{R:.7e}\n")
    return nx * ny * nz, nz * a


def stage_bed(args):
    w = args.w
    ly = half_width(w)
    d = HERE / "out" / f"bed_w{w}"
    d.mkdir(parents=True, exist_ok=True)
    n, h = write_loose_lattice(d / "lattice.csv", ly)
    settle_steps = int(round(args.settle_secs / DT))
    rel = os.path.relpath(d, ROOT)
    toml = common_toml(ly, h + 0.02, rel) + f"""
[[particles.insert]]
source = "file"
file = "{rel}/lattice.csv"
format = "csv"
material = "steel"
radius = {R}
density = {RHO_G}
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[obermayr_blade]
mode = "prepare_bed"
lock_rotation = true
output_csv = "bed.csv"
z_surface = {Z_SURF}
box_lx = {X_LEN}
box_ly = {ly - 0.001}

[[run]]
name = "settle"
steps = {settle_steps}
thermo = 2000
dt = {DT:.6e}
"""
    (d / "config.toml").write_text(toml)
    print(f"bed w={w}: {n} lattice particles, ly={ly}, dt={DT:.3e}, steps={settle_steps}")
    subprocess.run([binary(args), str(d / "config.toml")], cwd=ROOT, check=True)


def stage_cut(args):
    w, z = args.w, args.z
    ly = half_width(w)
    bed = HERE / "out" / f"bed_w{w}" / "bed.csv"
    d = HERE / "out" / f"cut_w{w}_z{z}"
    d.mkdir(parents=True, exist_ok=True)
    # Sec 3.3.2: particles are removed at the initial blade position so the
    # blade gets in touch with the material gradually.
    zb = Z_SURF - z / 1000.0
    kept = 0
    with open(bed) as fin, open(d / "start.csv", "w") as fout:
        rd = csv.reader(fin)
        next(rd)
        fout.write("x,y,z,radius\n")
        for row in rd:
            x, y, zz, r = map(float, row)
            in_blade = (BLADE_X0 - BLADE_THICK - r < x < BLADE_X0 + r
                        and y < w / 2000.0 + r and zz > zb - r)
            if in_blade:
                continue
            fout.write(",".join(row) + "\n")
            kept += 1
    steps = int(round((TRAVEL / V_SIM) / DT)) + 2000
    if args.max_steps:
        steps = min(steps, args.max_steps)
    rel = os.path.relpath(d, ROOT)
    toml = common_toml(ly, Z_SURF + 0.06, rel) + f"""
[[particles.insert]]
source = "file"
file = "{rel}/start.csv"
format = "csv"
material = "steel"
radius = {R}
density = {RHO_G}
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[obermayr_blade]
mode = "blade"
lock_rotation = true
output_csv = "blade_force.csv"
sample_interval = 400
z_surface = {Z_SURF}
blade_x0 = {BLADE_X0}
blade_yc = 0.0
blade_width = {w / 1000.0}
cutting_depth = {z / 1000.0}
blade_height = {BLADE_HEIGHT}
blade_thickness = {BLADE_THICK}
rake_angle_deg = {RAKE_DEG}
blade_speed = {V_SIM:.6e}
blade_start_step = 2000
blade_friction = {MU_BLADE}
blade_kn = {KN:.6e}
blade_kt = {KT:.6e}
blade_restitution = {RESTITUTION:.6f}

[[run]]
name = "cut"
steps = {steps}
thermo = 10000
dt = {DT:.6e}
"""
    (d / "config.toml").write_text(toml)
    print(f"cut w={w} z={z}: {kept} particles, v={V_SIM:.4f} m/s, steps={steps}")
    subprocess.run([binary(args), str(d / "config.toml")], cwd=ROOT, check=True)


# ── Analysis ────────────────────────────────────────────────────────────────
FIT_X0 = 0.010   # ASSUMPTION: skip first 10 mm (blade engagement transient)
# Pass band: the paper's own DEM (Pasimodo) deviates from its measurement by
# max |rel| = 38.6 % (w50 z20) and RMS 16 % over the 9 steel cases; we require
# each case within +-40 % of the measured H0 and the 9-case RMS within 25 %.
BAND_CASE = 0.40
BAND_RMS = 0.25


def load_ref():
    ref = {}
    with open(HERE / "obermayr2011_reference.csv") as f:
        rows = [l for l in f if not l.startswith("#")]
    for r in csv.DictReader(rows):
        if r["material"] == "steel_balls":
            ref[(int(r["w_mm"]), int(r["z_mm"]))] = (
                float(r["h0_meas_n"]), float(r["h0_obermayr_sim_n"]),
                float(r["h0_mckyes_n"]))
    return ref


def fit_case(path):
    import numpy as np
    data = np.genfromtxt(path, delimiter=",", names=True)
    x, fx = data["x_disp"], data["fx"]
    # blade_force.csv stores the summed blade force ON the particles; the
    # blade pushes soil in +x, so the draft (soil resistance on the blade,
    # pointing -x) has magnitude H = +fx.  Half domain -> double.
    h = 2.0 * fx
    m = x >= FIT_X0
    if m.sum() < 5:
        return None
    slope, h0 = np.polyfit(x[m], h[m], 1)
    resid = h[m] - (h0 + slope * x[m])
    return dict(x=x, h=h, h0=h0, slope=slope, rms=float(np.sqrt((resid ** 2).mean())),
                xmax=float(x.max()))


def stage_analyze(args):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = load_ref()
    pdir = HERE / "plots"
    pdir.mkdir(exist_ok=True)
    rows, fits = [], {}
    for (w, z), (meas, osim, mck) in sorted(ref.items()):
        p = HERE / "out" / f"cut_w{w}_z{z}" / "blade_force.csv"
        f = fit_case(p) if p.exists() else None
        fits[(w, z)] = f
        if f is None:
            rows.append(dict(w_mm=w, z_mm=z, h0_meas=meas, h0_obermayr=osim,
                             h0_dirt="", rel_err="", status="WITHHELD"))
            continue
        rel = (f["h0"] - meas) / meas
        rows.append(dict(w_mm=w, z_mm=z, h0_meas=meas, h0_obermayr=osim,
                         h0_dirt=round(f["h0"], 3), slope_n_per_m=round(f["slope"], 2),
                         osc_rms_n=round(f["rms"], 3), x_max_mm=round(1000 * f["xmax"], 1),
                         rel_err=round(rel, 4),
                         status="PASS" if abs(rel) <= BAND_CASE else "FAIL"))
    keys = ["w_mm", "z_mm", "h0_meas", "h0_obermayr", "h0_dirt", "slope_n_per_m",
            "osc_rms_n", "x_max_mm", "rel_err", "status"]
    with open(HERE / "results.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: r.get(k, "") for k in keys})
    done = [r for r in rows if r["status"] != "WITHHELD"]
    osim_rel = [(v[1] - v[0]) / v[0] for v in ref.values()]
    print("Obermayr Pasimodo vs measured: max|rel| = %.3f, RMS = %.3f" % (
        max(abs(e) for e in osim_rel), math.sqrt(sum(e * e for e in osim_rel) / len(osim_rel))))
    for r in rows:
        print(r)
    if done:
        rms = math.sqrt(sum(r["rel_err"] ** 2 for r in done) / len(done))
        allpass = all(r["status"] == "PASS" for r in done) and rms <= BAND_RMS
        print(f"DIRT: {len(done)}/9 cases run, RMS rel err = {rms:.3f} (band {BAND_RMS}), "
              f"per-case band +-{BAND_CASE}: {'PASS' if allpass else 'FAIL'}")

    # Fig 13/14 analogues.
    colors = {20: "#1f77b4", 40: "#ff7f0e", 60: "#2ca02c"}
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
    for z in DEPTHS_MM:
        ws = list(WIDTHS_MM)
        axs[0].plot(ws, [ref[(w, z)][0] for w in ws], "--o", color=colors[z], label=f"measured z={z}")
        axs[0].plot(ws, [ref[(w, z)][1] for w in ws], ":", color=colors[z], label=f"Obermayr DEM z={z}")
        dw = [(w, fits[(w, z)]["h0"]) for w in ws if fits[(w, z)]]
        if dw:
            axs[0].plot(*zip(*dw), "-s", color=colors[z], label=f"DIRT z={z}")
    axs[0].set_xlabel("blade width w (mm)")
    axs[0].set_ylabel("H0 (N)")
    axs[0].set_title("steel balls: H0 vs w (cf. Fig. 13)")
    axs[0].legend(fontsize=7)
    wcol = {50: "#1f77b4", 100: "#ff7f0e", 200: "#2ca02c"}
    for w in WIDTHS_MM:
        zs = list(DEPTHS_MM)
        axs[1].plot(zs, [ref[(w, z)][0] for z in zs], "--o", color=wcol[w], label=f"measured w={w}")
        axs[1].plot(zs, [ref[(w, z)][1] for z in zs], ":", color=wcol[w], label=f"Obermayr DEM w={w}")
        dz = [(z, fits[(w, z)]["h0"]) for z in zs if fits[(w, z)]]
        if dz:
            axs[1].plot(*zip(*dz), "-s", color=wcol[w], label=f"DIRT w={w}")
    axs[1].set_xlabel("cutting depth z (mm)")
    axs[1].set_ylabel("H0 (N)")
    axs[1].set_title("steel balls: H0 vs z (cf. Fig. 14)")
    axs[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(pdir / "h0_vs_w_and_z.png", dpi=130)

    fig, axs = plt.subplots(3, 3, figsize=(12, 9), sharex=True)
    for i, z in enumerate(DEPTHS_MM):
        for j, w in enumerate(WIDTHS_MM):
            ax = axs[i][j]
            f = fits[(w, z)]
            if f:
                ax.plot(1000 * f["x"], f["h"], ".", ms=2, color="0.5", label="DIRT H(x)")
                xx = np.linspace(0, f["xmax"], 10)
                ax.plot(1000 * xx, f["h0"] + f["slope"] * xx, "-", color="C3", label="DIRT fit")
            ax.axhline(ref[(w, z)][0], ls="--", color="k", label="measured H0")
            ax.axhline(ref[(w, z)][1], ls=":", color="C0", label="Obermayr DEM H0")
            ax.set_title(f"w={w} mm, z={z} mm", fontsize=9)
            if i == 2:
                ax.set_xlabel("cutting distance x (mm)")
            if j == 0:
                ax.set_ylabel("draft H (N)")
    axs[0][0].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(pdir / "draft_vs_distance.png", dpi=110)
    analyze_triaxial(plt)
    print("wrote", pdir)


# ── Triaxial calibration check (Sec 2.3, 3.2) ───────────────────────────────
# The paper calibrates mu = 0.07 so that its non-rotational DEM reproduces the
# steel-ball triaxial friction angle phi = 18.3 deg (Sec 2.4.1, Fig. 4).  We run
# the same cubic frictionless-wall cell with mu = 0.07 and check that DIRT's peak
# phi (Eq. 24) lands near 18.3 deg.  Pre-registered band: +-3 deg.
TRI_L = 0.045          # cube side, > 10 particle diameters (Sec 2.3.1)
TRI_SIGMA3 = P_TYP     # ASSUMPTION: calibrate at the blade test's typical pressure
TRI_PHI_REF = 18.3     # Sec 2.4.1: measured phi for steel balls
TRI_PHI_BAND = 3.0
# Eq. (22): I = 3/2 hdot/h0 d sqrt(rho_g/sigma3) < 1e-2  ->  hdot < ~0.04 m/s.
TRI_AXIAL_SPEED = 0.005


def stage_triaxial(args):
    import random
    rnd = random.Random(3)
    d = HERE / "out" / "triaxial"
    d.mkdir(parents=True, exist_ok=True)
    a = 2.1 * R
    n1 = int((TRI_L - 2 * R) / a)
    with open(d / "lattice.csv", "w") as f:
        f.write("x,y,z,radius\n")
        for k in range(n1):
            for j in range(n1):
                for i in range(n1):
                    p = [R * 1.1 + a * q + rnd.uniform(-0.1, 0.1) * R for q in (i, j, k)]
                    f.write(f"{p[0]:.7e},{p[1]:.7e},{p[2]:.7e},{R:.7e}\n")
    L = TRI_L
    consol = int(round(args.consol_secs / DT))
    shear = int(round(args.shear_strain * 0.8 * L / TRI_AXIAL_SPEED / DT))
    rel = os.path.relpath(d, ROOT)
    walls = ""
    for name, ax, pos, nrm in (("x_lo", "x", 0.0, 1), ("x_hi", "x", L, -1),
                               ("y_lo", "y", 0.0, 1), ("y_hi", "y", L, -1),
                               ("z_lo", "z", 0.0, 1), ("z_hi", "z", L, -1)):
        f0 = TRI_SIGMA3 * L * L
        servo = "" if name == "z_lo" else (
            f"servo = {{ target_force = {f0:.6e}, max_velocity = 0.05, gain = 1.0e-2 }}\n")
        walls += f"""
[[wall]]
name = "{name}"
point_{ax} = {pos}
normal_{ax} = {float(nrm)}
material = "slip"
{servo}"""
    toml = f"""
[comm]
processors_x = 1
processors_y = 1
processors_z = 1

[domain]
x_low = -0.005
x_high = {L + 0.005}
y_low = -0.005
y_high = {L + 0.005}
z_low = -0.005
z_high = {L + 0.005}
boundary_x = "fixed"
boundary_y = "fixed"
boundary_z = "fixed"

[neighbor]
skin_fraction = 1.1
bin_size = {4.4 * R:.6e}

# ASSUMPTION: gravity off in the cell (the paper does not state it; at
# sigma3 ~ 2 kPa the self-weight of a 45 mm steel-ball column would be comparable).
[gravity]
gz = 0.0

[dem]
contact_model = "hooke"

[[dem.materials]]
name = "steel"
youngs_mod = {E_HAT:.6e}
poisson_ratio = 0.3
restitution = {RESTITUTION:.6f}
friction = {MU}
kn = {KN:.6e}
kt = {KT:.6e}

[[dem.materials]]
name = "slip"
youngs_mod = {E_HAT:.6e}
poisson_ratio = 0.3
restitution = {RESTITUTION:.6f}
friction = 0.0
kn = {KN:.6e}
kt = {KT:.6e}
{walls}
[[particles.insert]]
source = "file"
file = "{rel}/lattice.csv"
format = "csv"
material = "steel"
radius = {R}
density = {RHO_G}
columns = {{ x = 0, y = 1, z = 2, radius = 3 }}

[obermayr_blade]
mode = "triaxial"
lock_rotation = true
output_csv = "triaxial.csv"
sample_interval = 200
sigma3 = {TRI_SIGMA3:.4f}
shear_start_step = {consol}
axial_speed = {TRI_AXIAL_SPEED}

[[run]]
name = "triaxial"
steps = {consol + shear}
thermo = 5000
dt = {DT:.6e}

[output]
dir = "{rel}"
"""
    (d / "config.toml").write_text(toml)
    print(f"triaxial: {n1 ** 3} particles, sigma3={TRI_SIGMA3:.0f} Pa, consol={consol} shear={shear}")
    subprocess.run([binary(args), str(d / "config.toml")], cwd=ROOT, check=True)


def analyze_triaxial(plt):
    import numpy as np
    p = HERE / "out" / "triaxial" / "triaxial.csv"
    if not p.exists():
        print("triaxial: WITHHELD (no out/triaxial/triaxial.csv)")
        return None
    t = np.genfromtxt(p, delimiter=",", names=True)
    # Smooth the stress ratio over 5 samples (1000 steps) before taking the
    # peak, and ignore samples where the lateral servo is off its target by
    # more than 20 % (the peak must be a sigma3 = const peak, Sec 2.3.1).
    k = 5
    ratio = np.convolve(t["ratio_s1_s3"], np.ones(k) / k, mode="same")
    s3ok = np.abs(t["sigma3"] / TRI_SIGMA3 - 1.0) <= 0.2
    m = (t["eps1"] >= 0.005) & s3ok
    i = int(np.argmax(np.where(m, ratio, -1)))
    peak = float(ratio[i])
    phi = math.degrees(math.asin((peak - 1) / (peak + 1)))
    ok = abs(phi - TRI_PHI_REF) <= TRI_PHI_BAND
    print(f"triaxial: peak phi = {phi:.2f} deg at eps1 = {t['eps1'][i]:.4f} "
          f"(ref {TRI_PHI_REF} +- {TRI_PHI_BAND}) -> {'PASS' if ok else 'FAIL'}")
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    axs[0].plot(100 * t["eps1"], t["ratio_s1_s3"], "-", color="0.75", lw=0.8, label="raw")
    axs[0].plot(100 * t["eps1"], ratio, "-", color="C0", label="5-sample mean")
    sref = math.sin(math.radians(TRI_PHI_REF))
    axs[0].axhline((1 + sref) / (1 - sref), ls="--", color="k", label=f"phi = {TRI_PHI_REF} deg (measured)")
    axs[0].set_xlabel("axial strain eps1 (%)")
    axs[0].set_ylabel("sigma1 / sigma3")
    axs[0].legend()
    axs[0].set_title(f"DIRT triaxial, mu={MU}, sigma3={TRI_SIGMA3:.0f} Pa: peak phi={phi:.1f} deg")
    axs[1].plot(100 * t["eps1"], 100 * t["eps_v"], "-")
    axs[1].set_xlabel("axial strain eps1 (%)")
    axs[1].set_ylabel("volumetric strain eps_v (%) (+ = dilation)")
    fig.tight_layout()
    fig.savefig(HERE / "plots" / "triaxial.png", dpi=120)
    return dict(phi=phi, ok=ok)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["bed", "cut", "triaxial", "analyze", "params"])
    ap.add_argument("--consol-secs", type=float, default=0.5)
    ap.add_argument("--shear-strain", type=float, default=0.15)
    ap.add_argument("--w", type=int, default=100)
    ap.add_argument("--z", type=int, default=40)
    ap.add_argument("--settle-secs", type=float, default=0.5)
    ap.add_argument("--max-steps", type=int, default=0)
    ap.add_argument("--bin", default=str(ROOT / "target/release/examples/bench_obermayr2011_blade"))
    args = ap.parse_args()
    if args.stage == "params":
        print(f"p_typ={P_TYP:.1f} Pa E_hat={E_HAT:.4e} kn={KN:.4e} kt={KT:.4e} e={RESTITUTION:.4f} "
              f"m={MASS:.4e} dt={DT:.4e} v_sim={V_SIM:.4f} (v_exp={V_EXP}) "
              f"steps_cut={int(TRAVEL / V_SIM / DT)}")
        return
    {"bed": stage_bed, "cut": stage_cut, "triaxial": stage_triaxial, "analyze": stage_analyze}[args.stage](args)


if __name__ == "__main__":
    main()
