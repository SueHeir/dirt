# bench_obermayr2011_blade — Obermayr et al. (2011) bulldozer-blade draft force

Replicates the steel-ball blade experiment of **M. Obermayr, K. Dressler,
C. Vrettos, P. Eberhard (2011)**, *"Prediction of draft forces in cohesionless
soil with the Discrete Element Method"*, *Journal of Terramechanics*
**48**(5):347–358, doi:10.1016/j.jterra.2011.08.003.

A vertical rigid blade of width `w` is pushed at constant speed through a bed of
steel balls at cutting depth `z`. The measured quantity is the horizontal draft
force `H(x)` versus cutting distance `x`; the paper fits a line and compares its
intercept `H0` for `w = 50, 100, 200 mm` × `z = 20, 40, 60 mm` (Figs. 13–14).
The reference values (measured, Obermayr's own Pasimodo DEM, McKyes formula) are
in `obermayr2011_reference.csv`, extracted from the vector graphics of Figs.
13/14 (and 17/18 for gravel) of the PDF.

## What is taken from the paper

| Quantity | Value | Source |
|---|---|---|
| Particle radius (monodisperse) | `r = 1.75 mm` | Sec. 2.4.1 |
| Grain density | `ρg = 7850 kg/m³` | Sec. 2.4.1 |
| Contact law | linear spring–dashpot normal, constant-`kT` tangential spring with Coulomb cap | Sec. 2.2.1, Eqs. (7), (9), (10) |
| Normal stiffness | `kN = (π/2) Ê r` | Eq. (8) |
| Stiffness number | `κ = Ê/p = 7×10³` | Sec. 3.1.1, Eq. (19) |
| Tangential stiffness | `kN/kT = (2−ν)(1+ν)/(2(1−ν²)) ≈ 1.2` at `ν = 0.3` | Eq. (17) |
| Damping | ≈ 2 % of critical (we use `ζ = 0.02` → `e = 0.939`) | Sec. 2.2.1 |
| Local friction (triaxial-calibrated) | `μ = 0.07` | Sec. 3.2 |
| Particle rotation | **locked** (`ω = 0`, torque discarded) — the paper's substitute for rolling resistance | Sec. 2.2.3 |
| Time step | `Δt = a r √(ρg/Ê)`, `a = 0.18` (≈ contact period / 20) | Eq. (20) |
| Speed-up | inertia number `I = (v/10)√(ρg/p)`; paper accepts `I < 1.5×10⁻²`, we use `I = 10⁻²` → `v = 50 mm/s` | Eq. (26), Sec. 2.4.2 |
| Blade | single vertical blade, rake `α = 90°`, `w ∈ {50,100,200} mm`, `z ∈ {20,40,60} mm` | Sec. 2.4 |
| Box | 300 × 300 mm | Sec. 2.4 |
| Start-up | particles at the initial blade position are removed so the blade engages gradually | Sec. 3.3.2 |
| Evaluation | linear fit `H(x) = H0 + s x`, compare `H0` | Sec. 3.3.1, Fig. 12 |
| Triaxial calibration target | steel balls: `φ = 18.3°` | Sec. 2.4.1, Fig. 4 |

## Assumptions (not fixed by the paper)

1. **Typical pressure `p`** for `κ = Ê/p` is not printed. We use the lithostatic
   pressure at the mid depth `z = 40 mm` with the paper's McKyes bulk density
   `ρb = 5020 kg/m³` (Sec. 3.3.1): `p = 1970 Pa`, so `Ê = 13.8 MPa`,
   `kN = 3.79×10⁴ N/m`, `kT = 3.16×10⁴ N/m`.
2. **Half domain.** The blade centre-plane `y = 0` is a frictionless symmetry
   wall and forces are doubled. The lateral extent is `min(150 mm, w/2 + 75 mm)`
   (full half-box for `w = 200 mm`); the box length is 210 mm with the blade
   starting at `x = 30 mm` and travelling 60 mm.
3. **Box walls** are frictionless (as the paper's triaxial cell walls); the floor
   uses the particle friction.
4. **Soil–blade friction** = local `μ = 0.07`; blade contact uses the same
   `kN`, `kT`, damping as particle–particle contacts.
5. **Bed preparation.** A jittered lattice is gravity-poured for 0.5 s and
   trimmed flat at `z_surface = 75 mm` (`BED_SUMMARY` in the bed log reports the
   resulting packing). The paper's steel balls are "dropped into the box", which
   is what this does; the paper does not print the packing.
6. **Fit window.** The first 10 mm of travel (engagement transient) is excluded
   from the `H0` fit.
7. **Triaxial cell.** 45 mm cube, frictionless servo walls at `σ3 = p`, gravity
   off, platen speed 5 mm/s (`I ≈ 1.3×10⁻³` from Eq. (22)).

## Pass band (fixed before running)

The paper's own DEM deviates from its measured `H0` by up to 38.6 % on a case
(w = 50 mm, z = 20 mm) and 16 % RMS over the nine steel cases. A replication of
that model cannot be expected to beat its authors' agreement, so the gate is:

- **per case:** `|H0_DIRT − H0_meas| / H0_meas ≤ 40 %`
- **all nine:** RMS relative error ≤ 25 %
- **triaxial:** peak `φ` (Eq. 24) within ±3° of the measured 18.3°.

## How to run

```bash
cargo build --release --example bench_obermayr2011_blade
B=examples/bench_obermayr2011_blade
python3 $B/sweep.py params                 # print derived constants
python3 $B/sweep.py triaxial               # calibration check -> out/triaxial/
$B/run_width.sh 50                         # bed + z = 20/40/60 cuts (also 100, 200)
python3 $B/sweep.py analyze                # results.csv + plots/
```

`OBERMAYR_BIN` overrides the binary path. The committed `out/*/blade_force.csv`
and `out/triaxial/triaxial.csv` regenerate every plot and `results.csv` with
`sweep.py analyze` alone.

## Results

RESULTS_PLACEHOLDER
