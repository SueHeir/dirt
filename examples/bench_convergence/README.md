# bench_convergence — timestep & particle-count convergence study

Every other `bench_*` example runs at a **single** timestep (`0.15 × dt_Rayleigh`,
the solver default), a **single** periodic box, and a **single** particle count,
then asserts the answer is close to a reference. None of them answers the three
questions a solver user actually has:

> How small must `dt` be, how large must the periodic box `L` be, and how many
> particles `N` do I need, before the key observables stop moving?

This example answers all three. It writes **no new Rust code** — it drives the existing
compiled benchmark binaries (`bench_hertz_rebound` and `bench_sphere_haff_cooling`)
through generated configs over ladders of resolutions, and watches the observables
converge.

## Three sub-studies

### A. Timestep convergence (deterministic)

A single glass sphere strikes a rigid wall (the `bench_hertz_rebound` setup,
`v0 = 1 m/s`) at `dt = f · dt_Rayleigh` for `f ∈ {0.5 … 0.015}`. Three observables
are tracked:

| observable | behaviour as `dt → 0` |
|---|---|
| coefficient of restitution (COR) | flat (already dt-independent) |
| contact duration `t_c` | → analytic Hertz `t_c`; coarse `dt` under-resolves the contact and the integer-step quantization makes it drift |
| peak overlap `δ_max` | → analytic Hertz `δ_max`, smoothly (2nd-order) |

For the **elastic anchor** (`COR = 1.0`) the contact is purely Hertzian, so `t_c`
and `δ_max` have exact closed forms
(`t_c = 2.87 (m²/(R E*² v0))^{1/5}`, `δ_max = (15 m v0²/(16 √R E*))^{2/5}`;
Johnson, *Contact Mechanics*, 1985). We show measured → analytic as `dt → 0`, and
the observed order of accuracy for `δ_max` comes out `p ≈ 2.0`, consistent with
the Velocity-Verlet integrator.

![Timestep convergence](plots/dt_convergence.png)

### B. Particle-count convergence (finite-size / statistical)

A freely cooling granular gas (the `bench_sphere_haff_cooling` setup) is run at
`N ∈ {200 … 1600}` held at a **fixed volume fraction** `φ = 0.07` (the periodic
box grows with `N`, so number density is constant), over 4 independent random
seeds each. The intensive observable is Haff's cooling time `t_c` from the
linearized free-cooling law

```
1/√(T/T0) = 1 + t / t_c      (Haff 1983, T ∝ t⁻² late-time)
```

The insertion leaves a fixed margin at the box faces, so the particles fill only 56 % of the box at
the start for `N = 200` and 76 % for `N = 1600`, which can bias the trend with `N` in studies B and C;
this has not been measured.

As `N` grows the **mean `t_c` plateaus** and the RMS residual of the Haff fit falls from
1.19 to 0.55 %. The run-to-run scatter falls from 2.3 to 1.6 %, but not steadily, so four
seeds do not confirm the `1/√N` trend drawn in the plot.

![Particle-count convergence](plots/n_convergence.png)
![Cooling curves](plots/cooling_curves.png)

### C. Box-size convergence (periodic finite-size check)

The fixed-density Haff ladder is also an explicit periodic box-size sweep:
`L/d` grows while `φ = 0.07` stays fixed.  The measured observable is the
seed-mean Haff cooling time `t_c`; the finite-size error
`|t_c(L) - t_c(L_max)| / t_c(L_max)` must decrease monotonically as `L` grows, and
the next-largest box must be within 2 % of the largest-box limit.

**Latest run: FAIL, 8/9.** The error no longer falls steadily: 2.44, 1.14, 1.50, 0 %
(3.80, 2.27, 1.64, 0 % before the December 2026 fixes). The trajectories changed with the
order and timing of the neighbor list. The step that breaks the order is 0.36 %, below the
seed-to-seed scatter of 1.2–2.3 % over four seeds, so this gate cannot decide the trend.

![Box-size convergence](plots/box_size_convergence.png)

## Running

```bash
source ~/projects/.build-env
python3 examples/bench_convergence/sweep.py            # generate + start + graph
# or step by step:
python3 examples/bench_convergence/sweep.py generate   # write per-case configs
python3 examples/bench_convergence/sweep.py start       # build + run all sims -> CSV
python3 examples/bench_convergence/sweep.py graph       # validate + plot + report.md
```

`graph` prints a PASS/FAIL for each check and exits non-zero if any fail, so the
example plugs straight into the regression harness
(`~/projects/automation/bin/run-bench.sh examples/bench_convergence`).

All sims are **reproducible**: the timestep study is deterministic and the
cooling study seeds its RNG explicitly, so the numbers (and the pass/fail verdict)
are identical run to run.

## Findings (this material / setup)

- **Recommended timestep:** `dt ≲ 0.25 · dt_Rayleigh` keeps COR, `t_c` and `δ_max`
  within 2 % of the fully-resolved value. The solver default `0.15 · dt_R` sits
  comfortably inside this — a data-backed justification for the default.
- **Recommended particle count:** `N ≥ 400` for a `< 1 %` Haff-fit residual and
  `< 3 %` run-to-run scatter on `t_c` at this `φ`. Smaller boxes still recover the
  correct cooling law but with more finite-size noise.
- **Recommended periodic box:** `L/d ≥ 14.41` keeps the seed-mean `t_c` within 2 %
  of the largest-box result in this ladder (`18.16` before the December 2026 fixes). The
  errors are comparable to the seed-to-seed scatter, so the ladder does not separate the
  two.

The generated report with the exact numbers is written to `report.md`.

## What this does and doesn't establish

- It is a **numerical convergence** study (does the discrete solution approach a
  limit as `dt → 0`, `N → ∞`?), not a new physical validation — the underlying
  contact physics is validated by the individual `bench_*` examples this driver
  reuses. See `examples/VALIDATION.md`.
- Study A's elastic anchor is a genuine analytic check; the damped case and
  Studies B/C are self-convergence / finite-size checks against the
  fully-resolved or largest-box run, not against an independent reference.
- The recommended `dt`/`N`/`L` are for **these materials and setups**; stiffer
  materials, larger overlaps, or denser packings shift the numbers, but the
  procedure (and this driver) transfers directly.
