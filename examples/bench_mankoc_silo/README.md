# bench_mankoc_silo — Mankoc et al. (2007) flat-bottom silo discharge

Replicates **Mankoc, Janda, Arévalo, Pastor, Zuriguel, Garcimartín & Maza (2007)**,
*"The flow rate of granular materials through an orifice"*, *Granular Matter*
**9**(6):407–414 (`arXiv:0707.4550`), across orifice ratios `R = D0 / dp = 1.5..100`.

## Physics & Reference Law

Mankoc et al. (2007) demonstrated experimentally (3D cylindrical and 2D monolayer
flat-bottom silos) and numerically (2D DEM) that the classical Beverloo law
`W_b = C' (R - k)^α` cannot simultaneously fit small and large orifices over two
decades of `R = D0 / dp`. Setting `k = 1` (exact geometric exclusion at the orifice
edges) and introducing an exponential finite-orifice correction yields Eq. (3):

```text
W_b = C' * (1 - (1/2) * exp(-b * (R - 1))) * (R - 1)^α
```

with `α = 3/2` in 2D and `α = 5/2` in 3D. In dimensionless form
`W_b^* = W_b / sqrt(g / dp)`:

- Published Mankoc et al. (2007) Fig. 7 2D reference (`dp = 1.00 mm`, `g = 9.81 m/s²`):
  `C'_* = 108 / sqrt(9.81 / 0.001) = 1.0904`, `b = 0.23`.

## Setup

- **Geometry**: 2D monolayer flat-bottom silo (`y = 0.5 dp`, out-of-plane forces and
  velocities constrained to zero) with width `L = max(2.5 D0, D0 + 30 dp, 50 dp)`
  satisfying Mankoc Section I's finite-size criteria.
- **Orifice**: Central flat-bottom opening of clear width `D0` flanked by two
  `C^1`-continuous fixed orifice-lip spheres (radius `0.5 dp`, tags 1 and 2) flush
  with the flat bottom plates so geometric exclusion is exact `D0 - dp`.
- **Contact model**: Hertz-Mindlin (`E = 5e7 Pa`, `ν = 0.3`, `e = 0.5`, `μ = 0.5`)
  with Ai et al. (2011) **Type-C rolling resistance** (`rolling_model = "type_c"`,
  `μ_r = 0.02`, `η_r = 0.3`).
  Against walls the rolling torque is constant (`wall_model_fallback = true`).
- **Recirculation & jamming**: Grains exiting `R <= 25` are recirculated to the top
  free surface to keep Janssen bed height constant (Mankoc Section II.C). For small
  orifices (`R < 5`), stalls/jams are detected and unjammed via a localized upward
  velocity pulse (analog of Mankoc's compressed-air jet), measuring flow rate over
  active flowing time (Mankoc Section II.A–B).

## How to Run

```bash
python3 examples/bench_mankoc_silo/sweep.py            # bounded smoke gate
python3 examples/bench_mankoc_silo/sweep.py full       # full R = 1.5..100 sweep
python3 examples/bench_mankoc_silo/sweep.py generate   # generate configs + CSVs
python3 examples/bench_mankoc_silo/sweep.py run        # build + run all R cases
python3 examples/bench_mankoc_silo/sweep.py graph      # fit, validate, plot
```

## Latest Full-Sweep Results (`linux-x86_64`, `x86_64`)

- **Status:** **PASS (7/7 gates)** across `R = 1.5..100` (13 cases: 11 resolved flow `R = 2.5..100`, 2 jam-dominated `R = 1.5, 2.0`).
- **Asymptotic Beverloo exponent (`R >= 10`):** `n = 1.5487` (target `1.50 ± 0.15`), `R² = 0.999980`.
- **Mankoc Eq. (3) fit:** `C'_* = 1.2892` (Mankoc 2D ref `1.0904`, rel. err `18.23%`), `b = 0.3973` (ref `0.23`), log-RMS `= 0.0677` (`< 0.1426` for asymptotic Beverloo `k = 1`). Before the December 2026 fixes: `b = 0.4573`, log-RMS `= 0.1137`.
- **Jamming transition (not gated):** `R <= 3.0` exhibits arches/jams (23, 19, 3, 1 jams); `R >= 4.0` flows continuously (0 jams). The onset is below Mankoc Section II.A (`R_c ≈ 5`); `R = 4.0` jammed twice before the December 2026 fixes, and each `R` is a single run.

