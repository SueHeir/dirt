# DIRT Scientific Validation

This document is restricted to physical/scientific validation and cross-code
comparisons. Each included benchmark compares a DIRT simulation with an
analytical result, experimental or empirical reference, published simulation,
or another solver such as LAMMPS.

Numerical convergence, reproducibility, MPI correctness, API contracts, and
build compatibility are tracked separately in
[`VERIFICATION.md`](VERIFICATION.md).

The intent is to be useful *and* honest: each section states the result, then says
plainly where the test is weak — an idealization, an empirical fit, a check that is
really self-consistent (confirming a model returns its own input), or a regime that
isn't reached.

> **Retired SPH glass-repose request (not a validation result).** The former SPH
> angle-of-repose campaign was removed from DIRT, so it has no current executable,
> result ledger, or figure in this DEM validation index. The auditable repository
> scope boundary and the conditions for any separate future study are recorded in
> [`RETIRED_SPH_GLASS_REPOSE.md`](RETIRED_SPH_GLASS_REPOSE.md). This link does not
> establish an angle, rolling-friction value, or calibration pass.

> **Awaiting a re-run.** The other benchmarks were run again after the contact-history,
> static-group and neighbor-list fixes of December 2026. These results are older:
>
> - `bench_lebc_shear`: the full sweep, which includes the frictionless comparison with
>   kinetic theory. Only the short smoke gate was run.
> - `bench_lpbf_recoating`: the 23 µm heap, the size trends that need it, and the two
>   sensitivity cases.
> - `bench_granular_conductivity`: the full profile run behind its plots. Only the short
>   smoke gate was run.
> - `bench_lammps_head_to_head`: the BPM throughput on 2, 4 and 8 ranks, which needs an idle
>   machine.
> - `bench_potyondy_cundall_bpm` and `bond_cantilever`: the default runs were repeated and
>   still fail; the static solutions and the 400 ms cantilever run were not.
> - `bench_hopper_beverloo`: the optional LAMMPS overlay, which its plots do not show.
> - `hopper_quiescence`: the long timing table. Its configuration stops on the overlap
>   guard, before and after the fixes.
> - `perf_mpi_scaling` and the `monkey_shear` campaign.
>
> Random insertion no longer lets particles overlap across periodic faces. This changes the
> start of the full runs of `bench_lebc_shear` and `bench_granular_conductivity` and of the
> sphere cases of `monkey_shear`, which were not repeated.
>
> Clump contacts are now damped with the mass of the whole body
> ([contact damping](../crates/dirt_clump/README.md#contact-damping)). The clump benchmarks
> were run again with it, except the rigid cases of `monkey_shear` and the drum throughput of
> `bench_lammps_head_to_head`.
>
> The rigid cases of `monkey_shear` are under review. Rigid clumps did not get the velocity profile
> that spheres got at the start of shear, so at low solid fraction their recorded stress mostly shows
> clumps at rest ([details](monkey_shear/ANALYSIS.md)). The rods of `bench_rod_shear_aspect_ratio`
> started at rest for the same reason. The spheres of `monkey_shear` at Φ ≤ 0.1 are not steady: their
> recorded temperature is 0.01 to 1.1 % of the steady one.

**Evidence tiers** (decreasing strength): *Analytical* — a closed-form reference;
*Cross-code* — agreement with LAMMPS, which tests implementation consistency under a
**shared** contact model, not correctness against physical reality; *Empirical /
law / qualitative* — only a functional form, scaling exponent, or trend, sometimes
against a correlation with fitted constants.

References are mostly analytical, empirical correlations, the experimentally-
established Maw curve (as a theory curve), or LAMMPS. The closest tie to a physical
experiment is `bench_kharaz_oblique`, which replicates Kharaz et al.'s (2001)
elastic-rebound protocol and anchors to their **measured** eₙ = 0.98 and μ = 0.092;
its curve-level check is still against the rigid-body/Maw theory those experimental
points confirmed, because the paper's per-point scatter lives only in paywalled
figures.

**These benchmarks catch real bugs.** The oblique-impact validation alone drove two
contact-model fixes — a tangential damping-sign error that was injecting energy, and
a requirement that a frozen contact partner also have its rotation frozen — and the
rebound benchmark surfaced a mislabeled damping constant (`SQRT_5_3` holds √(5/6)).
So the suite is doing its job, not just decorating passing runs.

**Wall friction (recent core change).** `dirt_wall` now applies a **Mindlin
tangential (sliding) spring with a Coulomb cap** on plane walls (using the
material's `friction`), with per-contact tangential history — not just normal force.
This unblocked `bench_sliding_friction` (now a clean flat-wall test) and let the
`bench_column_collapse` deposit come to rest as a finite pile instead of a runaway
monolayer (that bench is nevertheless **WITHHELD**, not failed: the
initial-condition audit below invalidated its exponent fits and its LAMMPS
comparison, so no exponent verdict — PASS, FAIL, or finite-size explanation — is
claimed from the retained run), and let
`bench_angle_of_repose` stand its
heap on a real frictional floor wall. Two examples still use a **frozen partner**
for legitimate reasons: `oblique_impact` uses a sphere–sphere contact to exercise
the *particle–particle* tangential model directly, and single-contact spin tests
such as `bench_sds_rolling` and `bench_twisting_friction` use frozen anchors to
isolate the rotational degree of freedom under a known normal load. `rolling_decay`
no longer uses a frozen floor sphere: it now runs on a real flat wall, so
`r_eff = R` exactly.

## LAMMPS and independent-code comparisons first

These are the most useful starting points for reading the ledger:

- [`bench_hertz_rebound`](#bench_hertz_rebound--hertzian-normal-rebound): DIRT
  and LAMMPS agree with the independently integrated Tsuji contact ODE.
- [`bench_oblique_impact`](#bench_oblique_impact--tangential-contact-vs-maw-1976):
  DIRT, LAMMPS, and the Maw theory curve.
- [`bench_kharaz_oblique`](#bench_kharaz_oblique--replicate-kharaz-gorham--salman-2001):
  DIRT and LAMMPS in the Kharaz wall-impact protocol against Maw and published
  experimental scalars.
- [`bench_nohistory_tangential`](#bench_nohistory_tangential--history-free-tangential-law):
  DIRT against the documented LAMMPS force law.
- [`bench_column_collapse`](#bench_column_collapse--granular-column-runout): the
  retained comparison is withheld because the two solvers started from different
  particle counts; the audit now fails that condition explicitly.
- [`bench_lebc_shear`](#bench_lebc_shear--lees-edwards-homogeneous-shear-rheometer):
  frictionless DIRT results against kinetic theory, LAMMPS, Fortran, and LIGGGHTS.
- [`bench_mdr_elastoplastic_normal`](#bench_mdr_elastoplastic_normal--mdr-elastic-plastic-normal-contact):
  DIRT against the LAMMPS MDR source equations.

`bench_mindlin_rescale_tangential` currently checks equations documented by
LAMMPS, not a separately executed LAMMPS trajectory.

---

# Tier 1 — Single-contact and single-particle mechanics

The strongest tests: small, deterministic setups compared to exact results. Some are
nonetheless partly *self-consistent* — noted where so.

## `bench_cundall_damping` — Cundall non-viscous global damping

A single free sphere is launched upward under gravity and spun under a constant
opposing torque while the `[[cundall]]` damping fix applies the documented
component-wise force/torque scaling. The sign of the mechanical power flips at the
apex and at zero spin, so the benchmark exercises both Cundall branches and fits
the exact piecewise-constant rates across γ ∈ {0.2, 0.5, 0.8}. All four DIRT rates
must match the analytical values within 1 %, and the linear acceleration branch is
also cross-checked against LAMMPS `fix damping/cundall`.

![Cundall fitted rates](bench_cundall_damping/plots/cundall_rates.png)

*Fitted DIRT linear/angular rates vs exact Cundall analytical rates; the shaded
band is the ±1 % PASS criterion used by the sweep, with LAMMPS overlaid for the
linear branch. Latest run: PASS, all rates within the 1 % gate.*

![Cundall damping traces](bench_cundall_damping/plots/cundall_traces.png)

*Velocity and angular-velocity traces showing the apex and zero-spin sign flips
that separate the piecewise-linear analytical branches.*

**Honest read:** the reference is an exact single-particle analytical solution for
the documented Cundall damping rule, so this is a sharp implementation check for
the fix. It does not test contacts or quasi-static pack relaxation; those are
covered by the broader granular benchmarks.

## `bench_chung_ooi_impact` — Chung & Ooi elastic normal impact

Chung & Ooi (2011) is a widely-used suite of standard test cases for *verifying DEM
codes* against known answers; this benchmark reproduces its elastic normal-impact
Tests 1 and 2 — a head-on sphere–sphere impact and a sphere–wall impact, where one
grain flies into another (or into a rigid plane) and bounces off. Both cases are
undamped (`restitution = 1`), so the collision is purely elastic and the reference is
the independent closed-form Hertz solution. The sweep checks maximum contact force,
contact duration, and peak overlap across relative impact velocities from 0.5 to 10
m/s; all 31 checks pass with force and overlap errors at round-off scale and
contact-duration errors below 0.5%.

![](bench_chung_ooi_impact/plots/max_force.png)

*Maximum contact force vs impact velocity for DIRT (points) and the Hertz
analytical reference (lines). The shaded band is the ±2% force PASS criterion;
both Chung & Ooi elastic normal-impact cases pass inside it.*

![](bench_chung_ooi_impact/plots/contact_time.png)

*Contact duration vs impact velocity for DIRT and Hertz. The shaded band is the
±2% contact-time PASS criterion; the remaining residual is integer timestep
resolution, and all cases pass inside it.*

![](bench_chung_ooi_impact/plots/max_overlap.png)

*Maximum overlap vs impact velocity for DIRT and Hertz. The shaded band is the
±2% overlap PASS criterion; both cases pass inside it.*

## `bench_hertz_rebound` — Hertzian normal rebound

A single glass sphere strikes a rigid wall; the benchmark sweeps impact velocity
(0.1–2 m/s) and Tsuji restitution input (0.5–1.0) and measures realized
restitution, contact duration, and peak overlap. The reference now integrates the
same one-degree-of-freedom Hertz–Tsuji contact equation independently, using the
Tsuji polynomial `beta = alpha(e)/sqrt(5)` and the same unclamped near-separation
force convention as the matched DIRT and LAMMPS cases. The previous plotted model
incorrectly used the logarithmic *linear-dashpot* inversion and clamped the force;
that was why it missed both codes.

![Measured vs input COR](bench_hertz_rebound/plots/cor_validation.png)

*Measured restitution vs the Tsuji input, DIRT (filled), LAMMPS (open), and the
independently integrated contact ODE. All three overlay. The dashed 1:1 line is
shown to make an important parameterization limit explicit: at low input values,
the Tsuji polynomial does not realize `measured COR = input COR`.*

![Contact duration](bench_hertz_rebound/plots/contact_duration.png)

*Contact duration vs impact velocity. DIRT and LAMMPS overlay the Tsuji ODE curves;
the black elastic-Hertz curve is the COR = 1 limit. Maximum DIRT–ODE error is
1.51 %, dominated by timestep resolution.*

![Peak overlap](bench_hertz_rebound/plots/peak_overlap.png)

*Peak overlap vs velocity. Dissipative cases fall below the elastic curve and
follow the Tsuji ODE; maximum DIRT–ODE error is 0.79 %. The elastic anchor sits on
the Hertz line.*

**Honest read:** **PASS for the implemented Hertz–Tsuji equation and DIRT–LAMMPS
parity.** Across 20 cases, maximum DIRT–ODE relative errors are 0.57 % in COR,
1.51 % in contact duration, and 0.79 % in peak overlap; maximum DIRT–LAMMPS COR
difference is 0.0015. This validates the implementation, not the naming of the
input: a configured value of 0.5 realizes about 0.614. Anyone requiring a target
physical COR must calibrate or replace that Tsuji mapping rather than assume 1:1.

## `bench_tsuji_target_cor` — physical target-COR calibration

This companion benchmark leaves the legacy `restitution` field untouched: it is
still the raw Tsuji/LAMMPS input. For a requested physical normal COR, the driver
invokes DIRT's `hertz_tsuji_raw_for_target_cor` conversion before writing DIRT and
LAMMPS cases with that same mapped value; a separately implemented dimensionless
Hertz--Tsuji ODE checks the conversion rather than supplying it.
The mapping is `beta = alpha(e_raw)/sqrt(5)`; for example, physical target 0.70
maps to raw input 0.601269 (and beta 0.112809). The ODE residual gate is 0.0005.

![Physical target vs realized COR](bench_tsuji_target_cor/plots/target_cor.png)

*DIRT (filled) and LAMMPS (open squares) realized COR against the declared physical
target. The green region is the DIRT ±0.015 gate. PASS: all 48 cases lie in band.*

![Physical target-COR error](bench_tsuji_target_cor/plots/calibration_error.png)

*Realized-minus-target COR through targets 0.50/0.70/0.90, velocities 0.25/1.0 m/s,
radii 2.5/5 mm, densities 1000/2500 kg/m³, and Rayleigh fractions 0.05/0.15. Dashed
lines are the ±0.015 gate. PASS: DIRT and LAMMPS stay within the plotted limits.*

**Honest read:** **PASS for the documented no-tensile-cutoff Hertz--Tsuji
convention.** The 48-case campaign passed target, ODE-inversion, and same-parameter
DIRT--LAMMPS parity gates. This is a contact-level calibration; mixed-material
contacts require calibration after DIRT's geometric per-pair raw-input mixing.

## `fiber_bond_breakage` — coupled axial plasticity and breakage

The `axial_plastic_stress_constant` scenario pulls a bonded-particle fiber
through the axial piecewise plastic envelope while `AxialStress` breakage is
active. The tensile threshold is in the post-yield hardening branch:
`sigma_break = 14 MPa` gives `eps_break = 0.018` from the analytical
elastic-plastic envelope, whereas an elastic-only calculation would break at
`eps = 0.014`. The validator reconstructs the coupled normal force from the
recorded plastic anchor and checks both the pre-break envelope and the
first-break strain.

![Coupled plasticity and breakage](fiber_bond_breakage/plots/plastic_breakage_coupled_validation.png)

*Measured axial force after plastic return-map versus the analytical
elastic-plastic envelope, with the active breakage threshold and ±5% first-break
strain gate shown. Latest run: PASS.*

## `bench_hooke_rebound` — linear-spring normal rebound (exact damped closed form)

Exercises the **Hooke** normal contact (`contact_model = "hooke"`, per-material
`kn`/`kt`) — the linear spring-dashpot branch of `contact.rs` that every other
benchmark leaves untouched (they all use Hertz). Two identical spheres collide
head-on; the driver sweeps input restitution (0.3–1.0) and relative impact
velocity (0.5–4 m/s) and gates the measured COR, contact duration, and peak
overlap against the **exact** analytical collision. Unlike Hertz, the linear
contact is a constant-coefficient damped harmonic oscillator, so it *has* a
closed-form solution with no free constants:

- **COR = e** exactly, because DIRT derives the Hooke damping ratio as the exact
  linear inversion `β = −ln e/√(π²+ln²e)`, and `exp(−πβ/√(1−β²)) = e`.
- **Contact duration** `t_c = π/ω_d = √(π²+ln²e)·√(m_eff/kn)` (half the damped
  period), **velocity-independent** — the signature of a linear contact.
- **Peak overlap** `δ_max = (v/ω_d)·e^(−βω₀t*)·sin(ω_d t*)`, scaling linearly with
  the impact speed.

Across all 20 cases the simulation matches every one of these to **≤ 0.05 %**
(COR to within 0.0005, contact time and overlap to a few 0.01 %), and both COR and
`t_c` are flat across impact speed to < 0.05 %.

![Measured vs input COR](bench_hooke_rebound/plots/cor_validation.png)

*Measured COR vs input restitution at four speeds. Points sit on the `COR = e` line
exactly and independently of velocity — the linear contact realizes its input
restitution with no calibration bias (contrast the Hertz/Tsuji rise above the line).*

![Contact duration](bench_hooke_rebound/plots/contact_duration.png)

*Contact duration vs input restitution against `t_c = π/ω_d`. Points lie on the
analytical curve at every velocity (curves for the four speeds coincide), confirming
the velocity-independent half-period of the damped linear oscillator.*

![Peak overlap](bench_hooke_rebound/plots/peak_overlap.png)

*Peak overlap vs impact velocity for each restitution. The linear `δ_max ∝ v`
scaling and the damping-dependent slope both match the closed form.*

**Honest read:** this is the strongest normal-contact check in the suite — an exact
damped closed form (not just the elastic limit, and not a calibrated mapping), so it
validates the linear stiffness, the restitution→damping derivation, and the
integrator simultaneously. It shares `bench_hertz_rebound`'s ~1–2 % contact-duration
floor from timestep quantization, but here the resolved error is far below it.

## `bench_hooke_wall_rebound` — linear-spring wall rebound

A single sphere strikes a real `dirt_wall` plane with
`contact_model = "hooke"`. This closes the wall-side Hooke normal-force check:
the reduced mass is the particle mass, `kn_ij` is the wall spring stiffness, and
`beta_ij` gives the exact linear spring-dashpot damping ratio. The sweep checks
measured COR, contact duration, peak overlap, and velocity-independence against
the same closed-form damped oscillator used for the particle-particle Hooke
benchmark, but with the rigid-wall effective mass.

![Measured vs input COR](bench_hooke_wall_rebound/plots/cor_validation.png)

*Measured wall rebound COR vs the exact `COR = e` reference; the gray band is the
PASS criterion.*

![Contact duration](bench_hooke_wall_rebound/plots/contact_duration.png)

*Measured wall contact duration vs the exact damped half-period; the gray band is
the PASS criterion.*

![Peak overlap](bench_hooke_wall_rebound/plots/peak_overlap.png)

*Measured peak overlap vs the closed-form wall collision reference; shaded bands
show the PASS criterion.*

## `bench_oblique_impact` — tangential contact vs Maw (1976)

A spin-free projectile strikes a frozen sphere obliquely; sweeping the incidence
angle traces the tangential restitution β(ψ₁). This validates DIRT's Hertz–Mindlin
tangential spring + Coulomb cap against the **full Maw–Barber–Fawcett (1976)**
solution (the textbook S-curve, experimentally confirmed by Kharaz et al. 2001) and
against LAMMPS's `granular` model.

![Tangential restitution vs incidence angle](bench_oblique_impact/plots/beta_vs_psi1.png)

*β = −v_s′/v_s vs non-dimensional incidence angle ψ₁: DIRT, LAMMPS, and the
gross-slip line. DIRT reproduces the whole S-curve — the β ≈ −1 sticking plateau at
low ψ₁, a microslip rise through a +0.32 peak near ψ₁ ≈ 3.3, and convergence onto the
analytical gross-slip branch — and matches LAMMPS to max |Δβ| ≈ 0.007.*

![Contact trace](bench_oblique_impact/plots/contact_trace.png)

*Per-step normal and tangential force during one collision (ψ₁ ≈ 1.7): DIRT and
LAMMPS trace an identical normal curve and the same tangential loading/unloading
hysteresis loop. Normal restitution stays ≈ 0.985 independent of tangential velocity,
confirming the normal and tangential models are decoupled.*

**Honest read:** this is now a genuine analytical + cross-code validation across the
full regime, not just the gross-sliding limit — the strongest tangential test in the
suite. Still no direct comparison to raw experimental points (it matches the Maw
*theory* curve), and the projectile is aimed dead-centre so the impact normal is
exact.

## `bench_nohistory_tangential` — history-free tangential law

Two identical glass spheres are held at fixed normal overlap and driven through a
reversing tangential-velocity path. The `linear_nohistory` force is checked against
the documented LAMMPS `pair_granular` velocity-Coulomb law
`F_t = min(μ|F_n|, η_t|v_t|)` with zero stored tangential displacement, while the
default history model is run on the same path as a contrast case.

![History-free tangential force vs LAMMPS reference](bench_nohistory_tangential/plots/nohistory_tangential_lammps.png)

*DIRT `linear_nohistory` points lie on the LAMMPS documented law, with the Coulomb
cap and the `sweep.py` PASS tolerance shown directly. The history model retains an
elastic force at zero tangential velocity, demonstrating that the new mode is
genuinely history-free rather than a relabeled Mindlin path.*

**Honest read:** this is a deterministic single-contact law check, not an
integrated collision validation. It strongly pins the history-free force expression
and Coulomb cap, but the tangential damping coefficient is identified from the
sub-cap branch before checking the full documented `min()` shape.

## `bench_mindlin_rescale_tangential` — Mindlin unloading rescale

Two identical spheres are held at prescribed overlaps: first tangentially loaded
at fixed peak overlap, then normally unloaded with zero tangential velocity. The
benchmark checks `history`, `mindlin_rescale`, `mindlin_rescale/force`, and
`linear_nohistory` against the documented LAMMPS recurrences for the unloading
gate `history <- history * a/a_prev`.

![Mindlin unloading rescale](bench_mindlin_rescale_tangential/plots/mindlin_rescale_unload.png)

*DIRT unloading forces against the documented recurrence. The pass gate verifies
that `mindlin_rescale` drops quadratically relative to displacement-history
Mindlin during unload, `mindlin_rescale/force` scales its elastic-force history,
and `linear_nohistory` remains zero when `v_t = 0`.*

**Honest read:** this is an isolated force-law benchmark, not a free collision.
That is intentional: prescribed positions remove integrator noise and expose the
load-unload history update directly. It is equation-level parity with a documented
LAMMPS recurrence; an independently executed LAMMPS unloading trajectory has not
yet been added.

## `bench_kharaz_oblique` — replicate Kharaz, Gorham & Salman (2001)

Reproduces Kharaz et al.'s (2001) elastic-rebound *experimental protocol* — a 5 mm
alumina sphere on a **flat glass anvil** (a real `dirt_wall` z-plane) at fixed impact
speed Vᵢ = 3.85 m/s, sweeping the incidence angle — and plots the paper's
rebound/spin curves: rebound angle, tangential restitution eₜ = v_t′/v_t, and
non-dimensional rebound spin Rω′/Vᵢ vs incidence angle.

![Kharaz rebound/spin curves](bench_kharaz_oblique/plots/kharaz_rebound_spin.png)

*Normal restitution is flat at eₙ = 0.986 across the whole 5°–80° sweep (within
0.006 of Kharaz's measured 0.98). In the sliding regime (Θᵢ ≳ 32.5°) the rebound angle,
tangential restitution and spin match the exact rigid-body impulse kinematics to
three decimals; below it DIRT traces the Maw micro-slip S-curve (eₜ minimum ≈ 0.62
near 20°, spin peak ≈ 0.39 near 30°) — the characteristic Kharaz shape.
Open squares are the matched LAMMPS wall-impact cases and overlay the DIRT points.*

**Honest read:** the flat wall (vs the frozen sphere used by `bench_oblique_impact`)
keeps the contact normal +z at all angles, so eₙ is exactly angle-independent — the
faithful Kharaz geometry. The quantitative check is against the exact rigid-body
sliding kinematics + the Maw theory Kharaz's data confirmed, anchored to Kharaz's
**measured** scalars eₙ = 0.98 and μ = 0.092. The 16-angle matched LAMMPS sweep
uses the same wall geometry, Tsuji damping, Mindlin history, and explicit damping
limit. Maximum DIRT–LAMMPS differences are 0.00074 in eₜ, 0.00045 in
`Rω'/Vᵢ`, 0.0105° in rebound angle, and 0.00260 in contact-point β. The
paper's per-point glass-anvil scatter lives only in its paywalled figures; if
digitised, it drops into `kharaz_experiment.csv` and is overlaid automatically.
So this is the suite's closest tie to a physical experiment, but still not a
raw-point comparison.

## `bench_sliding_friction` — slip-to-roll transition

A sphere is launched horizontally with no spin onto a **flat frictional wall** (a real
`dirt_wall` z-plane with Mindlin friction). Kinetic friction decelerates it and spins
it up until the contact stops sliding, after which it rolls without slipping.
Rigid-body mechanics predicts `a = μg`, transition `t* = 2v₀/(7μg)`, and a final
rolling speed `v_f = (5/7)v₀` that is **independent of μ**; all three are checked
across μ ∈ {0.2,0.3,0.5,0.7} and v₀ ∈ {0.5,1,1.5} (tolerances 8 % / 10 % / 3 %).

![Slip to roll](bench_sliding_friction/plots/slip_to_roll.png)

*Centre velocity vₓ (solid) and surface speed Rω (dashed) vs time. vₓ falls and Rω
rises until they meet at the (5/7)v₀ plateau (the slip→roll transition); the predicted
t* lines mark where each case stops sliding.*

![Deceleration vs friction](bench_sliding_friction/plots/decel_vs_mu.png)

*Fitted sliding deceleration vs μ, on the `a = μg` line.*

![Final speed vs launch speed](bench_sliding_friction/plots/vfinal_vs_v0.png)

*Final rolling speed vs launch speed, on the `(5/7)v₀` line — and μ-independent, the
non-trivial prediction.*

**Honest read:** now a clean flat-wall test (the earlier giant-frozen-sphere floor
that blew up neighbor binning is gone). The `(5/7)v₀` plateau is model-independent, so
it genuinely tests the Hertz–Mindlin tangential law; `a = μg` is partly
self-consistent (the cap is μ|Fₙ| by construction). Gross sliding only; no LAMMPS.

## `bench_polydisperse_mixing` — per-pair mixing rules (R*, E*, e_ij, μ_ij)

Single binary collisions between spheres of **unequal radius** and/or **different
material**, checking that DIRT combines the two particles' properties with the
right per-pair rules: reduced radius `R* = r1 r2/(r1+r2)`, effective modulus
`E* = e_eff_ij`, restitution `e_ij = √(e1 e2)`, and friction `μ_ij = √(μ1 μ2)`.
Where `bench_hertz_rebound`/`bench_oblique_impact` validate the single-material
normal/tangential laws, this isolates the **mixing**.

*Head-on (free–free), elastic:* peak overlap and contact duration match undamped
Hertz theory evaluated with the mixed `R*`, `E*`, `m*` to **≤ 0.1 %** across `R*`
1.6–2.5 mm and `E*` 4.8e9–3.7e10 Pa (COR = 1.000). *Restitution mixing:* the
realized COR of a cross pair `(e1,e2)` equals that of a same-material reference at
`e_ref = √(e1 e2)` to Δ ≤ 0.001 — a calibration-offset-free way to confirm the
geometric-mean rule. *Oblique (frozen target, gross sliding):* the
tangential/normal impulse ratio equals `√(μ1 μ2)` to **≤ 3.5 %**, lying far closer
to the geometric than the arithmetic mean.

![Mixing validation](bench_polydisperse_mixing/plots/mixing_validation.png)

*Left: elastic head-on peak overlap vs Hertz theory (mixed R*, E*) — on the 1:1
line. Right: oblique gross-sliding impulse ratio tracks the configured geometric
mean √(μ1 μ2). The arithmetic mean is shown only as a negative control: if DIRT
were wired to the wrong common mixing rule, the points would move toward that
line. It is not presented as a competing physical reference.*

**Honest read:** analytical references, but for the model DIRT implements — this
confirms the mixing arithmetic is wired up, not which mixing rule is physically
"true" for a given pair (a modelling choice). The friction check carries a small
consistent ~2–3.5 % deficit from end-of-contact micro-slip (the Coulomb cap is not
held for the entire contact), covered by a 5 % tolerance; it still separates
cleanly from the arithmetic mean. Equal density throughout, so `m*` varies through
radius only.

## `bench_rolling_decay` — flat-wall constant rolling-resistance deceleration

A sphere set in pure rolling on a real flat `[[wall]]` floor is decelerated by
DIRT's `rolling_model = "constant"` wall rolling-resistance couple. With the
Mindlin sliding spring enforcing the no-slip constraint and a flat wall giving
`r_eff = R` exactly, the analytical deceleration is the constant
`a = (5/7)·μ_r·g`. The sweep checks μ_r ∈ {0.02, 0.05, 0.10}; all three fitted
rates match the exact line to below the 2 % gate and the slip stays below the
1 % pure-rolling gate.

![Velocity decay](bench_rolling_decay/plots/velocity_decay.png)

*Speed vs time for three rolling-friction coefficients (solid) on the analytical
constant-deceleration lines (dashed); pure rolling (v = ωR) held to < 1 % slip.*

![Deceleration vs rolling friction](bench_rolling_decay/plots/deceleration_vs_mu_r.png)

*Fitted deceleration vs μ_r on the `(5/7)μ_r g` flat-wall line; DIRT (filled) and,
when present, LAMMPS `rolling sds` (open). The DIRT gate is 2 % against the
constant-model analytical rate; the optional LAMMPS overlay/cross-code gate uses
the saturated SDS cap on the same flat floor.*

**Honest read:** largely **self-consistent** — the rate is derived from the same couple
the code applies, so it confirms the integrator reproduces the model's own coefficient,
not the rolling model vs experiment. This benchmark covers the constant rolling model
on wall contacts, not the particle-particle SDS rolling spring dynamics; the latter is
covered separately by `bench_sds_rolling`. The optional LAMMPS comparison is a
cross-code check against saturated `rolling sds`, not an independent experiment.

## `bench_sds_rolling` — SDS (spring-dashpot-slider) rolling model

`bench_rolling_decay` above exercises only the `constant`-torque rolling model; this bench
covers `rolling_model = "sds"` (contact.rs). An upper sphere on a frozen anchor is seated at
the static Hertz overlap (`F_n = m g`) and given a pure rolling spin about a horizontal axis;
sliding friction is off, so the only ⊥-normal couple is the SDS rolling resistance. Two
regimes are validated against the model's *own* closed form (F_n = m g, r_eff = R/2,
I = (2/5) m R²):

- **Elastic (cap disengaged):** the couple `τ = −k_r δ − γ_r ω` makes the spin obey the exact
  damped oscillator `I δ̈ + γ_r δ̇ + k_r δ = 0`. The over-damped case gives an exponential ω
  decay (dominant eigenvalue |s₁| = 194.3 s⁻¹) matched to **0.10 %** of ω₀; the under-damped
  case *oscillates* — the spring reverses the spin — matched to **0.56 %**. A springless
  (k_r = 0) control is off by 2.4 % / 131 %, so the rolling spring is genuinely exercised.
- **Coulomb cap (slider saturated):** under a large sustained spin the couple holds at
  `τ_max = μ_r F_n r_eff`, giving the exact constant rate `α = (5/4) μ_r g / R`. The fitted
  saturated slope matches to **0.00 %** across μ_r ∈ {0.05, 0.10, 0.20}.

![Elastic decay](bench_sds_rolling/plots/sds_rolling_elastic.png)

*Rolling spin ω(t) for the over- and under-damped elastic cases (DIRT points) on the exact
damped-oscillator solution (black); the springless k=0 curve (red dotted) is clearly wrong.*

![Coulomb cap](bench_sds_rolling/plots/sds_rolling_cap.png)

*Saturated spin-down for three μ_r on the analytical `α = (5/4) μ_r g / R` lines (dotted).*

**Honest read:** **self-consistent by design** — the acceptance is to validate the SDS model
against *its own* analytical rate/steady state, which is what the elastic eigenvalues and the
Coulomb cap are. The springless control makes the elastic check discriminating (it fails if
the spring term is dropped). The same SDS rolling model is documented in LAMMPS
`pair_granular` (rolling `sds`); the analytical dynamics here are model-defining, not
DIRT-specific.

## `bench_twisting_friction` — constant and SDS twisting spin-down

Two equal spheres are stacked on the contact normal: the lower sphere is frozen and
the upper sphere is seated at the static Hertz overlap so `F_n = mg`, then spun
purely about the normal. Because the contact point lies on the spin axis, there is
no sliding or rolling; the only active couple is twisting friction. For equal
spheres, `r_eff = R/2` and `I = (2/5)mR²`, so both twisting models are checked
against the exact spin-down rate `α = (5/4)·μ_tw·g/R`.

- **`constant` twisting** applies the Coulomb torsional couple directly.
- **`sds` twisting** winds up its torsional spring-dashpot-slider, reaches the same
  cap `τ_max = μ_tw F_n r_eff`, and is fitted after the short wind-up.

The sweep covers μ_tw ∈ {0.05, 0.10, 0.20} for both models. PASS requires the fitted
spin-down rate to match the analytical rate within 3 %, off-axis spin below 0.1 %
of the initial spin, and lateral drift below 10 µm. The committed run reports all
six fitted rates on the analytical line to round-off, with zero off-axis spin and
zero lateral drift.

![Twisting spin-down](bench_twisting_friction/plots/twist_spindown.png)

*ω_z(t) for constant and SDS twisting on the analytical linear spin-down traces;
the SDS cases are fitted after the brief spring wind-up.*

![Twisting spin-down vs μ_tw](bench_twisting_friction/plots/spindown_vs_mu_tw.png)

*Fitted spin-down rate vs μ_tw for both twisting models on
`α = (5/4) μ_tw g / R`; latest committed result: PASS.*

**Honest read:** self-consistent and deliberately narrow. This proves the twisting
couple, saturation cap, torsional-history path, and purity of the normal-axis torque
in an isolated enduring contact. It does not validate twisting friction against an
external experiment, nor does it exercise arbitrary multi-contact spin histories.

## `bench_jkr_adhesion` — adhesive pull-off

Two glass spheres are brought slowly into contact, held while a short-range adhesive
force bonds them across the interface, then pulled apart quasi-statically until the
bond snaps. While separating, the contact carries a *tensile* (attractive) force
rather than the usual repulsion; the benchmark records the largest tension reached
just before the spheres let go — the pull-off force — and sweeps the work of adhesion
`w` (the interfacial surface energy), comparing each measured pull-off to the JKR
value `F = (3/2)πwR*`.

![Pull-off vs work of adhesion](bench_jkr_adhesion/plots/pulloff_vs_surface_energy.png)

*Pull-off force vs work of adhesion (markers) on the JKR line — exactly linear
(R² = 1, < 0.001 % error).*

![Force vs separation](bench_jkr_adhesion/plots/force_separation.png)

*Normal force vs surface separation: Hertzian repulsion while overlapping, then a flat
tensile −F_adh plateau in the gap until snap-off.*

**Honest read:** the near-perfect agreement is **by construction** — DIRT models
adhesion as a *constant* attractive force set to exactly `(3/2)πwR*`, and the test
measures that constant. It validates the sweep/linearity wiring, not emergent contact
mechanics (no Maugis contact-area law, hysteretic neck, or adhesive stiffness); the
flat plateau is that simplification made visible.

## `bench_dmt_sjkr_cohesion` — DMT pull-off & SJKR cohesion (distinct from JKR)

Covers the *other two* attractive branches of `dirt_granular::contact` and exercises
adhesion-model selection. **DMT arm:** with `adhesion_model = "dmt"` the pull-off is
measured against `F = 2πwR*` (which, unlike JKR, has no gap regime — the constant
attraction is realized inside overlap and read at the `δ→0` limit); a JKR reference
case confirms the DMT/JKR ratio is `4/3` (measured **1.3332**). **SJKR arm:** with
`cohesion_energy = c` the area-proportional cohesion `F_coh(δ) = c·π·R*·δ` is isolated
by differencing against a pure-Hertz baseline at matched overlap (both at
`restitution = 1`, so the shared Hertz term cancels exactly), then checked for
linearity in `δ` (slope `cπR*`) and in `c` (slope-of-slopes `πR*`).

![DMT pull-off vs w](bench_dmt_sjkr_cohesion/plots/dmt_pulloff_vs_w.png)

*DMT pull-off (markers) on `2πwR*` (solid); JKR `1.5πwR*` (dashed) shown for contrast —
model selection moves the response between the two lines (ratio 4/3).*

![SJKR cohesion vs overlap](bench_dmt_sjkr_cohesion/plots/sjkr_cohesion_vs_overlap.png)

*Isolated SJKR cohesion (Hertz − SJKR difference, markers) linear in overlap on the
`c·π·R*·δ` area-law line (solid) for every `c`.*

**Honest read:** like `jkr_adhesion`, the magnitudes match **by construction** — DMT's
constant `2πwR*` and SJKR's `cπR*δ` are exact closed forms and the test recovers them.
What this benchmark adds beyond `jkr_adhesion` is coverage of the DMT and SJKR code
paths and a concrete, non-trivial **model-selection** check (the `4/3` ratio and the
qualitatively different area-law, which unlike JKR/DMT vanishes at separation). It does
not validate emergent contact-area mechanics (no Maugis neck or adhesive stiffness).

## `bench_liquid_bridge_cohesion` — pendular liquid-bridge force and wet heap trend

Adds the opt-in `liquid_bridge_model = "willett2000"` capillary bridge force for
near-contact particle pairs. The single-contact arm separates two spheres and
checks the tensile normal force against Willett et al.'s closed-form expression
with an explicit rupture distance; the latest maximum relative error is
`4.24e-13` against a `1e-9` gate. This force arm runs with `skin_fraction = 1.0`,
so bridge-only samples prove the DEM cutoff includes the configured rupture
distance instead of relying on extra neighbor skin. A dry identity arm also compares the default dry
configuration to `liquid_bridge_model = "off"` with nonzero liquid parameters and
requires byte-identical traces.

![Pendular liquid-bridge force](bench_liquid_bridge_cohesion/plots/bridge_force.png)

*DIRT liquid-bridge force versus the Willett et al. (2000) closed form, including
the configured rupture cutoff. Latest run: PASS.*

The macro arm reuses the lifted-cylinder angle-of-repose protocol at small scale
and checks the established wet-granular trend: adding pendular liquid bridges
increases the static angle of repose (Hornbaker et al. 1997; Tegzes et al. 1999).
The latest high-liquid case is `1.25 deg` above dry (`13.79` against `12.54 deg`), so
the `2.00 deg` gate **fails**. The earlier PASS (`2.71 deg`) came from runs that lost
contact history when the neighbor list swapped the order of a pair, and is withdrawn.
Each case is a single run of 260 particles, and the difference changed from `0.53` to
`1.25 deg` when only the neighbor list changed, so one run per case cannot decide this
trend.

![Wet angle-of-repose trend](bench_liquid_bridge_cohesion/plots/wet_repose_trend.png)

*Static heap angle versus liquid bridge volume per contact. Latest run: FAIL; the
reference is a qualitative trend rather than a universal quantitative angle.*

**Honest read:** the single-contact force is a direct closed-form implementation
check, not an independent wetting experiment. The heap check asks whether the
new force raises a bulk angle by a set amount, and it does not currently show that. The absolute angle is setup-dependent and
intentionally gated only as a trend.

## `bench_fiber_crossover` — friction at a bonded-fiber crossover

Two bonded-sphere fibers are laid perpendicular so they touch at a single crossing
contact — like two crossed sticks resting on each other. A fixed normal load presses
them together while the upper fiber is dragged sideways across the lower one; the
tangential force first rises elastically (the contact grips), then flattens once the
junction starts to slide. The benchmark reads that sliding plateau and checks it
against the Coulomb limit `F_slide = μN` as the normal load is swept.

![Sliding force vs normal load](bench_fiber_crossover/plots/fslide_vs_N.png)

*Sliding force vs normal load on the μN line with the fitted slope (recovers μ = 0.4
to within 0.06).*

![Tangential force vs displacement](bench_fiber_crossover/plots/ft_vs_displacement.png)

*Tangential force vs displacement for one case: the linear Mindlin static rise, then
the μN sliding plateau.*

**Honest read:** **self-consistent** — it checks the friction cap returns μ, using the
*measured* normal force, so the ratio test is somewhat circular. A useful unit-level
contact-model check, not an independent validation.

## `bond_fiber_tensile` — axial BPM stiffness self-check

A straight chain of 11 spheres joined end-to-end by bonded-particle-model (BPM)
bonds is stretched lengthwise, like pulling on a slender rod. As the fiber elongates
each bond carries an axial force set by its stiffness `K_n = E A / L`; the benchmark
reads the stress–strain slope of the *middle* bond (away from the loaded ends, so it
sees a clean uniform stress) and checks that it reproduces the input Young's modulus
`E` — i.e. that the stiffness configured on the BPM bond actually shows up as the
fiber's measured axial stiffness.

![BPM fiber tensile stress-strain](bond_fiber_tensile/plots/fiber_stress_strain_validation.png)

*Measured stress-strain samples from the example run against the input-`E`
reference line. The shaded band is the ±1% pass band shown in the example README;
the fitted slope is 1.000050 GPa against 1.000001 GPa, a 0.005% relative error
(PASS).*

**Honest read:** self-consistent — this confirms the BPM material-mode stiffness
is propagated into axial force correctly for a simple uniform fiber. It is not an
independent material calibration or fracture validation.

## `bench_curtis_cantilever` — Guo/Curtis flexible-fiber cantilever

A 10-sphere bonded fiber is fixed at one end and loaded by a static transverse
point force at the free-end sphere. The sweep follows Guo, Wassgren, Hancock,
Ketterhagen, and Curtis (2013), Fig. 3-4: it compares normalized free-end
deflection vs normalized load to Euler-Bernoulli thin-beam theory, then checks
the along-fiber deflection and bending-moment distributions at
`|y0|/(L-rs) ~= 0.15`.

![Guo/Curtis cantilever load curve](bench_curtis_cantilever/plots/tip_deflection_vs_load.png)

*Normalized free-end deflection vs `F (L-rs)^2 / EI`. The shaded band is the
/-3 % PASS criterion; latest run: PASS, max relative error 2.795 %, with all 9
bonds intact.*

![Guo/Curtis cantilever profiles](bench_curtis_cantilever/plots/moment_deflection_profiles.png)

*Deflection and bending-moment profiles at normalized load 0.45. Latest run:
PASS, max absolute profile errors are 2.684 % for deflection and 1.636 % for
bending moment (2.828 % and 1.791 % before the static-group fix).*

**Honest read:** this is an analytical elastic-beam validation of the bonded-sphere
fiber response, not a fit to copied paper data. The highest load sits at the edge
of the small-deflection beam-theory regime by design, matching the paper's
distribution check; larger-deflection cases would need the large-deformation
reference rather than this straight Euler-Bernoulli line.

---

# Tier 2 — Free cooling (Haff's law)

`bench_sphere_haff_cooling` releases a periodic box of spheres with a random
velocity field and lets it cool through inelastic collisions. Because the
configured restitution is velocity-independent, the expected granular
temperature follows Haff, `T(t) = T₀/(1+t/tc)²`. The useful comparison here is
the direct DIRT–LAMMPS overlay and the linearity of `1/√T` in time.

![Sphere Haff cooling](bench_sphere_haff_cooling/plots/haff_cooling.png)

*Spheres only. Normalized temperature and energy partition for DIRT, with the
matched LAMMPS cooling curve overlaid.*

**Honest read:** this supports spherical-particle Haff cooling at curve level.
The clump and rod cooling figures have been removed from the validation ledger:
their start-up energy injection, re-zeroing after the transient, and calibrated
LAMMPS initialization obscure whether DIRT's multisphere dynamics are correct.
They should return only after the rotational-energy injection is understood. The
repeated seeded-ensemble dashboard is also omitted here; it remains a regression
artifact rather than primary scientific evidence. Its latest run **fails** for clumps: they cool
in `0.45` of the kinetic estimate, below the limit of `0.5` (`0.54` before contacts were damped
with the mass of the whole clump, `0.40` before the inertia of small clumps was corrected).

---

# Tier 3 — Bulk granular phenomena (empirical / qualitative)

Bulk behaviour against empirical correlations or trends — the weakest tier.

## `bench_angle_of_repose` — heap formation

A loose column of spheres is held inside an open-bottomed cylinder standing on a
frictional floor. The cylinder is lifted straight up and the now-unconfined column
slumps outward into a conical heap — the granular version of the classic
"lifted-cup" pile test. The angle the heap's flank makes with the floor is its
*angle of repose*, and the benchmark measures that angle as the grain–grain sliding
friction is increased. There is no exact analytical repose angle, so it checks only
the qualitative signature a correct model must show: the angle grows with friction,
is near-flat at μ = 0, and is reproducible across repeats.

**Experimental scope:** Elekes & Parteli (2021), doi:10.1073/pnas.2107965118,
report roughly 20–25° for millimetre glass beads prepared by hopper pouring. That
is not a valid gate for this lifted-column protocol: preparation history and the
contact parameters alter the result. In particular, their Table 1 uses
`mu_s = 0.5`, `mu_r = 0.05`, while this benchmark sweeps `mu_s`, fixes its `sds`
cap at `mu_r = 0.1`, and releases a pre-settled column rather than pouring.
No rolling-friction value is selected to hit that interval. A quantitative
experiment comparison requires a matched hopper protocol, independently specified
contact and uncertainty data, and a predeclared fixed-parameter replicate gate.

![Repose angle vs friction](bench_angle_of_repose/plots/theta_vs_mu.png)

*Mean repose angle vs sliding friction (±1 s.d. over repeats), with the "sensible" band
shaded. The angle increases monotonically with μ, from 0.0° to 13.2° — the qualitative
law a correct model must obey — though absolute values run low. Latest run: PASS.*

![Bounded angle-of-repose smoke gate](bench_angle_of_repose/plots/smoke_gate.png)

*Default harness smoke gate: the actual bounded μ = 0, 0.3, 0.5 check is plotted
against the flat-frictionless limit, the [10°, 40°] frictional pass band, and the
coarse increasing-trend criterion. Latest run: PASS, 4/4 checks passed.*

![Heap profiles](bench_angle_of_repose/plots/heap_profile.png)

*Settled surface height vs radius for each μ; flanks steepen with friction.*

**Honest read:** qualitative only — trend, sign, reproducibility, never an angle.
Absolute angles read low because the lift-and-collapse protocol mobilizes the surface,
and the sweep stops at μ = 0.5. The heap now stands on a
**real frictional floor wall** (the earlier frozen-bed workaround was removed once
`dirt_wall` gained tangential friction).

## `bench_column_collapse` — granular column runout

A quasi-2D column is released on a flat frictional floor; the intended comparison
is runout `L_f` versus the initial aspect ratio `a = H/L0` against Lube (2004) and
Lajeunesse (2004). The current sweep is **not valid scientific evidence** because
the DIRT and LAMMPS initial columns were not matched.

![Runout scaling](bench_column_collapse/plots/runout_scaling.png)

*Diagnostic only. Points are now placed at the aspect ratio computed from the
particle count actually present and an assumed packing of 0.60, not the requested case
label. The measured columns were 10–17% taller than that. The separation
between the two solvers mostly reflects different initial columns rather than a
validated difference in collapse physics. Latest run: FAIL, every DIRT case is 29–38%
short of its requested aspect.*

![Deposit profile](bench_column_collapse/plots/deposit_profile.png)

*Side view of the rest-state deposit for the representative case — with wall friction it
comes to rest as a finite pile rather than running to the wall.*

**Root cause:** DIRT's random non-overlap inserter exhausted its attempts well
before reaching the requested counts. Examples from the retained run logs are
`79/110` particles at requested `a=0.5` and `675/1100` at requested `a=5`. The
latter therefore had actual `a ≈ 3.08`, yet the old plot placed it at `a=5`.
LAMMPS used a taller insertion region and placed the full count. It also ran one
packing seed while DIRT was described as a three-seed mean. These are not
equivalent initial conditions, so neither the pointwise solver gap nor the old
fitted exponents support a finite-size or model conclusion.

The harness now computes `actual_aspect = H/L0`, plots that value, and fails any
case whose actual and requested aspect differ by more than 2%. A scientifically
useful rerun needs one complete set of initial particle coordinates supplied to
both codes, followed by a declared seed ensemble. Until then this benchmark is
**WITHHELD**, not a DIRT failure and not a cross-code validation.

## `bench_lebc_shear` — Lees-Edwards homogeneous shear rheometer

A triperiodic glass-bead box is sheared with native Lees-Edwards deformation. This
section retains only the strongest comparison: the **frictionless full sweep**
of Bagnold-normalized normal and shear stresses against Lun / extended kinetic
theory and independent LAMMPS, Fortran, and LIGGGHTS results. The frictional
μ(I), Φ(I), and Walton dashboards are calibration or cross-geometry trend plots;
they are not presented here as validation evidence.

![Kinetic-theory validation](bench_lebc_shear/plots/kt_validation.png)

*Older run, before the December 2026 fixes; the full sweep has not been repeated.
DIRT frictionless points over the kinetic-theory and cross-code references.
The acceptance tolerances remain in the benchmark harness. The plotting code no
longer draws the colored PASS bands; this committed image still contains them
because the full frictionless KT dataset needed to regenerate it is not present
in this checkout.*

**Honest read:** the useful evidence is the frictionless stress comparison.
Deviations near jamming are expected when enduring contacts leave the collisional
kinetic-theory regime. The removed Walton comparison mixed 2-D disks with 3-D
spheres and did not match the stress ratios closely enough to carry validation
weight. The glued-sphere rod shear section is also withheld until the multisphere
energy issue identified in the cooling tests is resolved. Its recorded PASS is under review:
the longest rods run with 13 of 19 requested rods, and a trial shows that the pressure trend
comes from the insertion region
([details](bench_rod_shear_aspect_ratio/README.md)).

## `bench_hopper_beverloo` — silo discharge rate

A tall, thin (quasi-2D) hopper is filled with grains and its bottom slot is opened,
letting the bed drain under gravity like sand through an hourglass. Once flow is
steady the discharge rate is essentially constant (independent of how much is left
above — the hallmark of granular, not fluid, outflow); the benchmark measures that
steady mass flow rate for five orifice widths and fits it to **Beverloo's empirical
correlation** `W ∝ (D − k·d)^(3/2)`, checking the width-scaling exponent.

![Beverloo scaling](bench_hopper_beverloo/plots/beverloo_W_vs_D.png)

*Discharge rate vs effective orifice width (log–log) with the power-law fit and the 3/2
reference; fitted exponent ≈ 1.57 (R² ≈ 0.99995).*

![Discharge curves](bench_hopper_beverloo/plots/discharge_curves.png)

*Cumulative discharged mass vs time per orifice width; the constant-slope region is the
steady rate W.*

![Published orifice comparison](bench_hopper_beverloo/plots/published_orifice_comparison.png)

*Normalized DIRT orifice-width scaling against Choi, Kudrolli & Bazant's 2005
quasi-2D silo fit `v* = 0.63 (W/d - 1)^1.48`. Latest run: PASS; DIRT keeps the
unchanged full-run exponent gate and compares as a slot exponent, not an absolute
prefactor.*

**Honest read:** the reference is itself an **empirical** fit (k ≈ 1.4 and the prefactor
are fitted), so this validates a correlation, not first principles — and only its
exponent/form. The latest measured 1.57 (1.53 before the
December 2026 fixes) is close to the textbook 3/2; finite hopper,
wedge-feed, and modest-width effects remain the main limitations. Choi et al. provide
a closer published quasi-2D slot comparison with exponent 1.48, but their flat-bottom
silo, depth, and velocity-based flow-rate measure mean this is still a normalized
exponent comparison, not a prefactor match. 2D slot only (the 3D `5/2` form is untested
and not directly comparable to this geometry).

## `bench_plate_sinkage` — pressure–sinkage

A plate is pushed into a settled bed; pressure vs sinkage is fit against the **Bekker**
terramechanics relation `p = (k_c/b + k_φ)·zⁿ`. Only the qualitative Bekker-form
checks are retained here: pressure should rise with sinkage and the wider plate
should carry more load. No agency-report or soil-specific parameter
comparison is claimed.

![Pressure vs sinkage (linear)](bench_plate_sinkage/plots/pressure_sinkage_linear.png)

*Pressure-sinkage on linear axes. The shallow response is plausible, but past about
10 mm the pressure rises and falls, by up to 32% from its peak. The latest run fails its
own exponent checks (n = 1.141 against at most 1.10, and 1.652 against at most 1.6).*

**Honest read:** **diagnostic, not quantitative validation.** Bekker is a fitted
soil correlation, and these softened grains, enhanced gravity, and thin periodic
geometry do not represent a specified soil. The departure at larger sinkage must
be investigated before fitting or publishing an exponent. The cluttered all-case
log-log fit and the former published-parameter overlay are intentionally omitted.

---

## `fiber_bond` — bonded-particle fiber mechanics

The non-`bench_` `fiber_bond` example runs five small bonded-sphere fiber cases
against Guo et al. (2018) or closed-form references: axial elastic stiffness,
cantilever static bending, free bending vibration using the discrete chain mass,
configured axial piecewise plasticity, and Guo trilinear bending plasticity. The
validator computes the measured quantity from each run's recorded bond kinematics
and compares it to the reference without changing the scenario tolerances.

![fiber_bond measured-vs-reference summary](fiber_bond/plots/fiber_bond_measured_vs_reference.png)

*Measured quantities divided by their Guo / closed-form references. The black
interval on each bar is the relevant PASS band (0.5 % axial elastic, 5 % bending
and axial plastic checks, 1 % bending-plastic cap). Latest regenerated run: PASS
for all plotted checks.*

![Guo/Curtis permanent bending profile](fiber_bond/plots/bending_plastic_permanent_profile.png)

*Final unloaded profile after the three Guo/Curtis load steps, compared with a
digitized Guo et al. Fig. 14(b) FEM step-3 profile at `α = 1.885 s^-1`. The
shaded band is the validator's max-error limit (`±0.075 L`); the vertical marker
is the plastic-zone estimate `x/L = 1 - M_p/(F_t^0 L) = 0.593`. Latest
regenerated run: PASS, RMS `|Δ(y/L)| = 0.0271`, max `0.0556`, free-end error
25.9% (limit 35%), and tail curvature 3.80% (limit 10%).*

**Honest read:** this is a deterministic mechanics validation for a short
bonded-particle chain, not an experimental fiber-calibration study. The plastic
axial case checks the configured piecewise envelope, while the bending-plastic
case checks Guo's trilinear yield law, kinematic-hardening trajectory, and
permanent-deformation profile for this single loading schedule.

## `fiber_bond_breakage` — BPM breakage criteria

This non-`bench_` validation example reuses the `fiber_bond` binary to exercise
six bond-breakage criteria: constant axial stress, constant axial strain,
per-bond Weibull axial stress, combined stress, combined strain, and
bending-only interaction-linear stress. The axial cases compare first-break
global strain to the analytical or weakest-bond Weibull prediction with a 5%
gate; the cantilever cases compare tip displacement at first break to the
Euler-Bernoulli estimate with the documented 35% discrete-chain gate.

![Fiber bond breakage criteria](fiber_bond_breakage/plots/breakage_criteria_validation.png)

*Each point is one breakage rule. Left: predicted axial break strain on the
horizontal axis and measured strain on the vertical axis; the three axial rules
sit almost exactly on the black 1:1 line. Right: the same comparison for
cantilever tip displacement. Those three points miss the beam estimate by
16–30% and pass only because the discrete-chain tolerance is a broad ±35%.*

**Honest read:** the axial criteria are sharp analytical checks. The cantilever
criteria are only coarse consistency checks; a 35% band is too broad to treat
their PASS labels as strong validation.

The statistical Weibull weakest-link distribution is gated in
`bench_bond_breakage`, which runs 60 independently seeded axial-stress Weibull
realizations. It keeps the per-seed weakest-bond prediction check and compares
the empirical first-break strain distribution to the analytical minimum-Weibull
CDF with a Kolmogorov-Smirnov gate.

![Seeded Weibull CDF and QQ validation](bench_bond_breakage/plots/weibull_cdf_qq.png)

*Empirical first-break strain CDF and QQ plot against the analytical
weakest-link Weibull CDF. Latest regenerated run: PASS, max per-seed error 3.8%
and KS `D = 0.075` below the 0.18 gate.*

## `bench_cundall_strack_biaxial` — quasi-2-D wall-cell measurement diagnostic

This runnable 197-grain wall-cell diagnostic records dense DIRT wall reactions,
volumetric strain, and contact/fabric observables. The primary Cundall--Strack
paper supplies apparatus provenance only: its Fig. 10 snapshots have no strain
registration and are not targets. An earlier periodic 2-D LAMMPS trace has been
removed rather than presented beside the finite-wall 3-D response; it was not a
protocol-comparable reference. This is a measurement diagnostic, not a completed
replication; the README documents the missing external trajectory requirement.

![Wall-cell diagnostic](bench_cundall_strack_biaxial/plots/stress_volume_response.png)

## `bench_potyondy_cundall_bpm` — Potyondy-Cundall BPM rock compression

This benchmark runs a reduced DIRT bonded-particle compression specimen with
the normal particle insertion, fixing/loading, auto-bonding, and
`CombinedStress` breakage plugins active. The comparison target is Potyondy &
Cundall (2004), Table 2 and Fig. 8(a): the stress-strain curve is normalized by
the PFC2D Lac du Bonnet granite macroproperties `q_u = 199.1 MPa` and `q_u/E =
0.00281`. The target curve in
`data/potyondy_cundall_2004_fig8a_digitized.csv` is an approximate hand
digitization of Fig. 8(a)'s low-confinement response. The single-layer specimen
uses an effective quasi-2D thickness.

The quantitative gates are deliberately normalized: peak strength must be within
12% of the Table 2 PFC2D `q_u`, peak/failure strain must be within 18% of
`q_u/E`, and the run must produce at least 20 bond breaks so the plotted crack
progression is not only a scalar strength check.

**Status: WITHHELD.** The earlier PASS (0.997 `q_u`, 71 broken bonds) is withdrawn: the
wrong particles were held. A bug in static groups made the platens grip the left and
right sides of the specimen instead of its bottom and top. With the correct rows
gripped, all three gates fail: no bond breaks by the end of the run (strain 0.0046),
and the recorded stress reaches 1.90 `q_u`. An independent static solution of the
bonded lattice reproduces the platen force to 0.1%, so the specimen is not calibrated
to Table 2: its first bond would break at about twice the target strain. The stress
recorder also omits bond shear and reads about 11% below the platen force.

![Potyondy-Cundall BPM compression](bench_potyondy_cundall_bpm/plots/stress_strain_and_cracks.png)

*DIRT live BPM stress-strain response against the digitized Potyondy-Cundall
Fig. 8(a) target. Latest run, with the correct rows gripped: FAIL, no bond breaks.*

## `bench_mdr_elastoplastic_normal` — MDR elastic-plastic normal contact

The MDR (Method of Dimensionality Reduction) contact model captures *elastic–plastic*
normal contact: press two grains together hard enough and the contact yields and
flattens permanently, so on release the force follows a different, stiffer path than
it did on loading and a residual dent is left behind. This benchmark drives a single
two-sphere contact quasi-statically through one such load–unload cycle at prescribed
overlaps, recording the normal force at each step, and compares the whole trace to the
particle-pair rigid-flat MDR equations in LAMMPS `GranSubModNormalMDR` — per-side
placement, elastic loading, first yield, plastic unloading with `deltaR`, MDR
contact-radius stiffness, and the adhesive tensile branch. The gate is `2e-10`
relative or `1e-8 N` absolute.

![MDR normal force trace](bench_mdr_elastoplastic_normal/plots/mdr_force_trace.png)

Current result: PASS; maximum relative error `3.721e-13`.

Until 2026-12-31 the model and this reference both used the modulus of the pair, half of the
`E/(1-nu^2)` that LAMMPS uses for each side, and agreed to `3.724e-13`. Elastic contacts were
half as stiff as Hertz. The peak force of this trace, set by yield, did not change. A unit test
now compares the elastic limit with Hertz.

(Contact heat conduction was removed from the codebase, so it is no longer a gap; it
will need a benchmark when re-added.)

## `bench_mankoc_silo` — Mankoc et al. (2007) flat-bottom silo discharge (R = 1.5..100)

Replicates **Mankoc, Janda, Arévalo, Pastor, Zuriguel, Garcimartín & Maza (2007)**,
*"The flow rate of granular materials through an orifice"*, *Granular Matter*
**9**(6):407–414 (`arXiv:0707.4550`), in a 2D monolayer flat-bottom silo built with
rough fixed-grain bottom walls (Section II.C), silo width `L = max(2.5 D0, D0 + 30 dp, 50 dp)`,
recirculation for `R <= 25`, and arch-zone unjamming pulses for `R < 5`. The contact
model exercises Hertz-Mindlin (`E = 5e7 Pa`, `ν = 0.3`, `e = 0.5`, `μ = 0.5`) with
**Ai et al. (2011) Type-C rolling resistance** (`rolling_model = "type_c"`,
`μ_r = 0.02`, `η_r = 0.3`). The full 13-point sweep spans `R = D0 / dp ∈ {1.5, 2.0,
2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 25.0, 50.0, 100.0}` (up to `59,370` grains
and `28,578` discharged beads at `R = 100`, run on `x86_64`).

| Metric | Measured (DIRT) | Reference / Gate | Verdict |
|---|---|---|---|
| Orifice ratio span `R = D0/dp` | 1.5 .. 100.0 (13 cases; 11 resolved flow `R = 2.5..100`, 2 jam-dominated `R = 1.5, 2.0`) | 1.5 .. 100 (Mankoc et al. 2007) | PASS |
| Jamming onset `R_c` (not gated) | `R ≤ 3.0` jams (23, 19, 3, 1 jams); `R ≥ 4.0` continuous (0 jams). Before the December 2026 fixes `R = 4.0` jammed twice | `R_c ≈ 5` (Mankoc Sec. II.A) | lower than the reference; one run per `R` |
| Monotonicity (`R ≥ 2.5`) | strictly increasing `W_b^* = 1.883 .. 1283.25` | strictly increasing | PASS |
| Asymptotic Beverloo exponent (`R ≥ 10`) | `n = 1.5487`, `R² = 0.999980` | `1.50 ± 0.15`, `R² ≥ 0.99` | PASS |
| Mankoc Eq. (3) prefactor `C'_*` (`R ≥ 50` asymptote) | `1.2892` (`18.23%` rel. diff.) | `1.0904` (Mankoc Fig. 7 2D), `≤ 30%` | PASS |
| Mankoc Eq. (3) decay constant `b` | `0.3973` (`> 0`) | `0.23` (Mankoc Fig. 7 2D), `b > 0` | PASS |
| Mankoc Eq. (3) log-RMS (`R = 2.5..100`) | `0.0677` | `≤ 0.15` and `<` asymp. Beverloo `k=1` (`0.1426`) | PASS |
| Global Beverloo fits (diagnostic) | `k = 1`: `C_* = 1.1515` (RMS `0.0871`); free `k = 1.222`: `C_* = 1.2404` (RMS `0.0489`) | systematic large-`R` residual tilt | — |

![Mankoc flow rate across R=1.5..100](bench_mankoc_silo/plots/mankoc_flow_rate.png)

*Dimensionless discharge rate `W_b^* = W_b / √(g/dp)` vs `R = D0/dp` across two full
decades (`R = 1.5..100`), overlaying Mankoc et al. (2007) Fig. 7 2D reference,
DIRT Mankoc Eq. (3) fit, and Beverloo `k = 1`. Open red circles mark the two
jam-dominated cases (`R = 1.5, 2.0`, `N < 15`), excluded from the curve fit.*

![Mankoc finite-orifice correction and residuals](bench_mankoc_silo/plots/mankoc_delta_and_residuals.png)

*Left: finite-orifice correction `Δ(R) = W_b^* / [C'_* (R - 1)^(3/2)]` rising, with
scatter, from `~0.78` at `R = 3` to `0.99` and `1.01` at `R = 50, 100`. Right: log-residuals showing the
systematic Beverloo `k = 1` tilt vs the flattened Mankoc Eq. (3) large-`R` asymptote.*

![Mankoc cumulative discharge curves](bench_mankoc_silo/plots/discharge_curves.png)

*Cumulative discharged bead count `N(t)` vs active flowing time for representative
orifice ratios (`R = 2.5` through `R = 100`).*

**Honest read:** **PASS (7/7 gates)** for reproducing Mankoc et al.'s (2007) 2D
flat-bottom silo discharge scaling across `R = 1.5..100`, the `3/2` asymptotic
Beverloo exponent (`1.5487`, `R² = 0.999980`) and the `Δ(R) < 1` small-orifice deficit
saturating to `1` at `R = 50, 100`. The jamming transition is not gated: this run stops
jamming between `R = 3` and `4`, below Mankoc's `R_c ≈ 5`. Weaknesses:
(1) at `R = 1.5` and `R = 2.0`, single 1.0–1.2 s runs are jam-dominated (`N = 3, 2`
beads across 23 and 19 unjamming pulses), so statistically converged avalanche rates
there would require an ensemble of 50+ avalanches; (2) the fitted `b = 0.397` is above
Mankoc's steel-bead `0.23`, and a global Beverloo fit with a free `k` describes the
points better than Eq. (3) (RMS `0.049` vs `0.068`); (3) the `18.23%` higher
asymptotic prefactor (`1.289` vs `1.090`) reflects softened Hertz spheres vs stainless
steel beads between glass panes; and (4) this is the 2D monolayer (`3/2` exponent),
not a 3D circular-orifice (`5/2`) silo. Companion unit-level analytical verification
for the two new `dirt_granular` contact laws added alongside this benchmark — full
hysteretic JKR normal contact (`adhesion_model = "jkr_full"`, all 5 analytical
landmarks + snap-off hysteresis to `< 1e-12`) and Ai et al. (2011) Type-C rolling
resistance (`rolling_model = "type_c"`, elastic stiffness/damping + plastic `f = 0`
cap) — lives in `crates/dirt_granular/src/contact/tests.rs` (42/42 tests pass).

## Summary table

| Example | Reference | Tier | Status / main gap |
|---|---|---|---|
| hertz_rebound | Hertz–Tsuji contact ODE + LAMMPS | analytical + cross-code | PASS for implemented equation; max DIRT–ODE errors 0.57% COR / 1.51% duration / 0.79% overlap and max DIRT–LAMMPS ΔCOR 0.0015; Tsuji input is not realized COR at low values |
| tsuji_target_cor | independently inverted Hertz--Tsuji ODE + LAMMPS | analytical + cross-code | PASS; 48 COR/velocity/size/density/timestep cases, DIRT target and DIRT--LAMMPS gates ±0.015, ODE inversion residual ≤0.0005 |
| hooke_rebound | linear damped-oscillator collision (COR=e, t_c=π/ω_d, δ_max) | analytical (strong, exact) | PASS; exact closed form (not just elastic), COR/t_c/overlap ≤0.05%; velocity-independence confirmed |
| oblique_impact | Maw 1976 + LAMMPS | analytical + cross-code (strong) | PASS; full S-curve; vs theory not raw experiment |
| mindlin_rescale_tangential | LAMMPS documented unloading recurrence | documented law | PASS at equation level; no independently executed LAMMPS trajectory |
| kharaz_oblique | Kharaz 2001 protocol + Maw + LAMMPS, anchored to measured eₙ, μ | analytical + experiment-anchored + cross-code (strong) | PASS; 16 matched LAMMPS angles, max Δeₜ 0.00074 / Δspin 0.00045 / Δβ 0.00260; raw glass-anvil scatter not digitised |
| sliding_friction | rigid-body slip-to-roll | analytical | PASS; (5/7)v₀ model-independent; a=μg partly self-consistent |
| rolling_decay | own-model rate + LAMMPS | analytical (self-consistent) | PASS; rate derived from same model |
| sds_rolling | own-model damped-oscillator + Coulomb cap | analytical (self-consistent) | PASS; elastic ω(t) to 0.1 %/0.56 % (springless control 2.4 %/131 %), cap slope 0.00 % |
| twisting_friction | own-model torsional spin-down | analytical (self-consistent) | PASS; constant and SDS twisting spin-down match α=(5/4)μ_tw g/R to round-off; off-axis spin and drift remain zero |
| jkr_adhesion | JKR pull-off | analytical (self-consistent) | PASS; measures its own constant force |
| dmt_sjkr_cohesion | DMT pull-off 2πwR* / SJKR area law cπR*δ | analytical (self-consistent) | PASS; adds DMT+SJKR paths & 4/3 model-selection check |
| liquid_bridge_cohesion | Willett 2000 pendular bridge + wet AoR trend | analytical + qualitative macro trend | PARTIAL; force max relative error 4.24e-13 and dry-off trace byte-identical (PASS); wet-heap trend FAILS since the contact-history fix: +1.25 deg over dry against a 2 deg gate (previously +2.71); one run per case cannot decide it |
| potyondy_cundall_bpm | Potyondy & Cundall (2004) Table 2 and Fig. 8(a) | digitized published simulation | WITHHELD; the earlier PASS gripped the wrong particles; with correct grips the peak is 1.90 `q_u` with 0 broken bonds, and the specimen is not calibrated to Table 2 |
| mdr_elastoplastic_normal | LAMMPS MDR pair loading/yield/plastic-unloading trace | LAMMPS source equations | PASS; max relative error 3.721e-13; full LAMMPS apparent-radius/free-surface MDR state intentionally not included |
| fiber_crossover | Coulomb limit μN | analytical (self-consistent) | PASS; ratio circular vs measured N |
| bond_fiber_tensile | input Young's modulus via `K_n = E A / L` | analytical (self-consistent) | PASS; fitted E = 1.000050 GPa vs input 1.000001 GPa (0.005% error) |
| curtis_cantilever | Guo/Curtis flexible-fiber cantilever load curve and profiles | analytical | PASS; tip curve max error 2.795%, deflection profile 2.684%, bending-moment profile 1.636%, 0 broken bonds |
| sphere haff | Haff law + LAMMPS | law + cross-code | PASS at curve level; clump/rod claims withheld pending multisphere energy audit |
| angle_of_repose | empirical (none exact) | qualitative | PASS; trends only; default bounded smoke gate PASSes 4/4 with committed pass-criterion graph; full sweep stands on real frictional wall |
| column_collapse | Lube/Lajeunesse (empirical) + intended LAMMPS cross-check | benchmark audit | WITHHELD; DIRT inserted only 60–72% of requested particles while LAMMPS used full counts, so old aspect labels, exponents, and cross-code conclusions are invalid |
| lebc_shear | Lun / extended kinetic theory + LAMMPS / Fortran / LIGGGHTS | kinetic theory + cross-code | PASS for frictionless stress comparison, not repeated since the December 2026 fixes; μ(I), Φ(I), and Walton dashboards omitted |
| hopper_beverloo | Beverloo (empirical) + Choi/Kudrolli/Bazant quasi-2D experiment | empirical correlation / published slot exponent | PASS; exponent 1.57 vs 1.5 and published 1.48; prefactor untested |
| plate_sinkage | Bekker form only | empirical / qualitative | DIAGNOSTIC; shallow trend plausible, deep-sinkage departure unresolved; no soil-specific parameter claim |
| mankoc_silo | Mankoc et al. (2007) Granular Matter 9(6):407-414 (`arXiv:0707.4550`) 2D flat-bottom silo | empirical / paper benchmark | PASS (7/7 gates) across `R = 1.5..100`; `n = 1.5487` (`R² = 0.999980`), `C'_* = 1.2892` vs `1.0904` (18.23%), `b = 0.397`, Mankoc log-RMS `0.0677 < 0.1426` asymp. Beverloo `k=1`; jamming onset between `R = 3` and `4`, not gated; `R = 1.5, 2.0` jam-dominated (`N < 15`) |
| lammps_head_to_head | live LAMMPS 22Jul2025 (`GRANULAR`, `RIGID`, `BPM`) | cross-code + MPI scaling | PASS (3/3 physics gates: pour `Δz = 0.128%`, rotating drum clumps steady avalanching `Δθ = 0.385°` over `t ∈ [1.2, 2.5] s`, BPM tension slope `2.73e-10` & exact `432` broken bonds); throughput: granular `0.59–0.68×` (5.39× at 8r), rigid drum `0.98×` (1r) to `0.88×` (8r), BPM `0.16×` (1r), WITHHELD on 2–8 ranks (bonds across ranks were missing) (`tag_to_index` HashMap per-step bottleneck) |

## What is not validated

- **Multisphere dynamics.** Clump and rod cooling show a start-up energy injection;
  clump/rod Haff and rod-shear claims are withheld pending an energy audit. The rod-shear
  run also contains no collisions, so its PASS does not test contacts.
- **Bond cantilever equilibrium.** The recorded 10 ms run is still oscillating and its
  gate reads a single sample, so it is not accepted. Its earlier agreement (0.61%) came
  from a run that held the wrong bead; the same sample is now 65% off. A 400 ms run
  settles within 0.4% of the point-load beam value; the gate has not been changed to
  use it.
- **BPM rock compression.** The earlier pass gripped the wrong particles. The specimen
  needs a calibration and a stress recorder that includes bond shear.
- **Wet-heap trend.** The high-liquid heap no longer exceeds the dry one by the gate, and
  one run per case cannot decide the trend.
- **Wet-fiber agglomerate breakage.** Four broad-tolerance points are insufficient;
  a larger, better-resolved sweep is required.
- **Granular-temperature conductivity.** The bounded smoke run checks only sign,
  finiteness, and order of magnitude; it is not scientific validation.
- **Plate sinkage at depth.** The deep-sinkage departure is unresolved and no
  soil-specific Bekker parameters are claimed. The harness gate has passed and failed as
  the neighbor list changed.
- **Column collapse.** The retained sweep used incomplete DIRT insertions and
  unmatched LAMMPS initial beds. A shared complete coordinate set is required
  before any runout exponent or cross-code conclusion is reported.
- **Direct experiment coverage remains sparse.** Most references are analytical,
  empirical correlations, published simulation trends, or LAMMPS. Shared-code
  agreement does not establish physical correctness.
- **Several analytical checks are self-consistent**, especially JKR,
  `fiber_crossover`, much of `rolling_decay`, and part of `sliding_friction`.
- **Viscous drag and prescribed motion** in `dirt_fixes` have no current scientific
  benchmark. Other general examples such as `granular_basic` and `lj_argon` are
  outside this ledger.

---

## `bench_lammps_head_to_head` — Live LAMMPS `GRANULAR`/`RIGID`/`BPM` Parity & MPI Strong Scaling

This benchmark runs DIRT directly head-to-head against the local LAMMPS binary
(`~/.local/bin/lmp`, **22 Jul 2025 - Update 4**, with `GRANULAR`,
`RIGID`, and `BPM` packages) from **identical generated initial states** across
three canonical multi-particle cases, gating both physics parity and
atom-steps/sec + MPI strong scaling (1, 2, 4, 8 ranks, median of 3 repetitions
on `linux-x86_64`, AMD Ryzen 9 9955HX 16-core, OpenMPI 5.0.10):

1. **Hertzian granular pour/packing (`granular_pour`, `GRANULAR`):** 1,000
   glass spheres (`R = 2 mm`, `E = 50 MPa`, `e = 0.5`, `μ = 0.3`) pouring under
   gravity onto a frictional floor wall. **PASS**: settled mean height
   `⟨z⟩_final` agrees to **0.128%** (`13.8707 mm` vs `13.8529 mm`), bulk
   packing fraction `φ` agrees to **0.128%** (`0.5709` vs `0.5716`), and
   full-trajectory `⟨z(t)⟩` RMSE is **0.045%** (gate `≤ 2%`). The height
   difference was `0.022%` before the December 2026 fixes. Scaling (16,000
   atoms × 3,000 steps): DIRT `16.99 → 91.49 M atom-steps/s` (`5.39×` at 8
   ranks, `0.59–0.68×` of LAMMPS `25.00 → 152.97 M`, `6.12×`).
2. **Rotating drum with multi-sphere rigid clumps (`rotating_drum`, `RIGID` +
   `GRANULAR`):** 300 touching 2-sphere rigid dimers (600 sub-spheres) in a
   rotating drum (`R_drum = 50 mm`, `Ω = 3 rad/s`, `μ = 0.5`, run for `2.5 s`
   / `250,000` steps through initial lift-up to `~47°` at `t ≈ 0.39 s` and six
   periodic slumping/avalanching cycles between `~29°` and `~46°`). **PASS**:
   over the post-avalanche steady window (`t ∈ [1.2, 2.5] s`), both codes
   satisfy the plateau gate (`|dθ/dt| = 1.80°/s` DIRT, `1.87°/s` LAMMPS vs
   gate `≤ 5.0°/s`, `< 1.3%` of `Ω = 171.9°/s`), steady-state bed COM lift
   angle agrees to **0.385°** (`37.599°` vs `37.983°`, gate `≤ 3.0°`), and COM
   radial offset agrees to **0.216% of `R_drum`** (`39.388 mm` vs `39.280 mm`,
   gate `≤ 5%`). Scaling (8,000 atoms / 4,000 dimers × 3,000 steps,
   1D axial decomposition): DIRT `9.26 → 51.49 M atom-steps/s` (`5.56×` at 8
   ranks; `0.96–0.98×` of LAMMPS on 1–2 ranks, `0.88–0.89×` on 4–8 ranks).
3. **Bonded-particle uniaxial tension/breakage (`bpm_tension`, `BPM`):**
   21×6×6 3D bonded bar (756 atoms, 1,980 bonds, `bpm/spring smooth no` vs
   `DemBondPlugin` `axial_strain` breakage). **PASS**: elastic slope agrees to
   **`2.73e-10`** (`71868.986878 N` vs `71868.986859 N`, gate `≤ 0.5%`), peak
   tensile force (`720.556326 N`) and failure strain (`0.0100`) match to all
   printed digits (`0.0%`), and post-fracture broken bond count matches
   **exactly** (`432` vs `432`). Scaling (11,520 atoms / 32,496 bonds × 4,000
   steps): DIRT `3.53 M` on one rank (`0.16×` of LAMMPS `21.86 M`). The rates on
   2, 4 and 8 ranks (`5.44`, `8.45` and `8.27 M`) are **withdrawn**: 144, 432 and 1,392 of
   the 32,496 bonds, those across rank boundaries, were missing. That bug is fixed, and
   the final kinetic energy no longer depends on the rank count.

LAMMPS itself ran up to `2.2×` faster than in the previous table, so the throughput
changes reflect the state of the machine as well as the code.

![Case 1: Granular pour parity](bench_lammps_head_to_head/plots/case1_granular_pour.png)
![Case 2: Rotating drum rigid clumps parity](bench_lammps_head_to_head/plots/case2_rotating_drum.png)
![Case 3: BPM uniaxial tension parity](bench_lammps_head_to_head/plots/case3_bpm_tension.png)
![MPI strong scaling head-to-head](bench_lammps_head_to_head/plots/mpi_strong_scaling.png)

**Honest read:** cross-code agreement proves equation-level parity under shared
models, not physical truth against experiment. Case 2 uses non-overlapping
touching dimers (exact analytical parallel-axis inertia in both codes) and an
example-local rotating cylinder wall (`dirt_wall::WallCylinder` does not yet
support `omega`). Case 3 exposes a concrete performance gap (`0.16×` of LAMMPS on one rank)
driven by `dirt_bond::bond_force` rebuilding a `HashMap<u32, usize>` every
timestep. Full details and reproduction
commands live in [`bench_lammps_head_to_head/README.md`](bench_lammps_head_to_head/README.md).

## `bench_lpbf_recoating` — metal LPBF blade recoating: Escano et al. (2018) and NIST AMS 100-56

**Evidence tier:** experiment (Escano, quantitative), verification (Escano
Fig. 8 wall friction), qualitative (NIST). **Result: FAIL on the main Escano
heap observables.**

Replicates **Escano et al. (2018)**, *Sci. Rep.* **8**:15079
(`10.1038/s41598-018-33376-0`, numbers checked against the PMC6180046 full
text). The setup is 316L powder, 67 µm and 23 µm (volume-weighted mean),
blade speed 11.5 mm/s, aluminium substrate, graphite side walls and a 1 mm
channel. It also takes the one checkable statement from **Whiting et al.,
NIST AMS 100-56 (2023)** (`10.6028/NIST.AMS.100-56`): D50 = 38.4 µm, blade
speed 60 mm/s, 40 µm layer over previously spread powder.

**Model.** Hertz–Mindlin (E = 1e7 Pa softened, e = 0.5, μ_pp = 0.5), full
hysteretic JKR (γ = 1e-4 J/m², Bo_g ≈ 0.64 at 67 µm and 5.4 at 23 µm) and
Type-C rolling resistance (μ_r = 0.05). **Only the wall μ values (0.25 Al,
0.18 graphite) come from the source.** The other contact parameters are
uncalibrated and were run once.

**Setup.** Each charge is packed as an 80° wedge and settled for 60–80 ms. KE
at blade start is 3e-16 to 5e-12 J, against about 2e-10 J during spreading.

**Pass band.** PASS iff the DIRT time-mean lies within the Escano mean ± 2 ×
Escano's reported frame-to-frame SD.

**Where it ran.** The 67 µm, Fig. 8 and NIST rows are from a December 2026 re-run on
x86_64. The 23 µm and size-trend rows are older: aarch64-apple-darwin, before the
contact-history fix. No verdict changed. Details are in
[`bench_lpbf_recoating/README.md`](bench_lpbf_recoating/README.md).

| Observable | DIRT | Reference / band | Verdict |
|---|---|---|---|
| Fig. 8 wall friction −a/g, single 67 µm sphere (verification) | μ_Al = 0.2502, μ_gr = 0.1801 | 0.25 / 0.18 ± 5% | PASS |
| Fig. 3 dynamic AoR, 67 µm | 20.9 ± 0.5° (63 snapshots) | 36 ± 2° → [32, 40]° | **FAIL** |
| Fig. 4 slope Ra, 67 µm | 8.4 ± 1.3 µm | 38 ± 11 → [16, 60] µm | **FAIL** |
| Fig. 5 slope surface flow speed, 67 µm | 12.8 ± 1.6 mm/s | 77 ± 7 → [63, 91] mm/s | **FAIL** |
| Fig. 6 cluster speed, 67 µm | 12.2 ± 0.4 mm/s | cluster B 67 ± 15 → [37, 97] mm/s | **FAIL** |
| Fig. 3 dynamic AoR, 23 µm (older run) | 17.7 ± 0.9° (47 snapshots) | 45 ± 4° → [37, 53]° | **FAIL** |
| Fig. 4 slope Ra, 23 µm (older run) | 15.1 ± 2.0 µm | 20 ± 6 → [8, 32] µm | PASS |
| Fig. 5 slope surface flow speed, 23 µm (older run) | no downslope-moving surface grains (NaN) | 50 ± 14 → [22, 78] mm/s | **FAIL** |
| PSD trends (AoR, v_slope, Ra/d̄ ordering; older run) | AoR reversed (−3.5°); Ra/d̄ 0.66 vs 0.15 correct | all three Escano orderings | **FAIL** |
| NIST Sec. 3: fastest flow ≥ several layers up, on heap incline (40 µm, the NIST operating point) | max 109 mm/s at x − x_b = 0.70 mm, z = 0.38 mm | in front of blade, z ≥ gap + 2·D50 | PASS |
| Same check at a 100 µm gap (our choice, not a NIST point) | max 84 mm/s at z = 0.173 mm | z ≥ 0.177 mm | FAIL |
| NIST Sec. 4 layer solid fraction / PSD shift | φ = 0.217 (40 µm), 0.241 (100 µm) | no number in the report | WITHHELD |

The three Escano figures are from the older complete run; the NIST figure is from the
re-run.

![Escano heap snapshots](bench_lpbf_recoating/plots/escano_heap_snapshots.png)
![Escano AoR and roughness](bench_lpbf_recoating/plots/escano_repose_and_roughness.png)
![Escano slope/cluster speeds and Fig. 8 friction](bench_lpbf_recoating/plots/escano_slope_and_cluster_speeds.png)
![NIST PST velocity fields](bench_lpbf_recoating/plots/nist_pst_flow_and_layer.png)

**Honest read: 3 PASS / 8 FAIL / 1 WITHHELD.**

**Why the Escano heap fails.** At 11.5 mm/s the DIRT heap does not
avalanche. It rides the blade as a sled over the μ = 0.25 aluminium floor:
95–98% of the grains ahead of the blade move faster than half the blade
speed, and the median vx is 0.81–0.91 of the blade speed. So the "slope
speed" equals the blade speed, not Escano's 50–77 mm/s surface flow. The
settled charge already sits at about 20° before the blade moves, so ~20° is
these parameters' own repose angle.

**Sensitivity (not gated, one parameter changed at a time).** μ_r = 0.20 or
γ = 1e-3 J/m² each lift the 67 µm angle only to about 28°, and the heap still
sleds (98% co-moving). Matching Escano needs something these spherical,
uncalibrated parameters do not supply: particle shape, a calibrated μ_r/γ
pair, or both. This benchmark does not attempt that calibration, because
calibrating to the very targets would make the gates circular.

**What does pass.**
- At NIST's 60 mm/s operating point the heap does flow: the incline runs
  faster than the blade, and the blade-frame field shows powder streaming
  back into the gap, as NIST Sec. 3 describes.
- The 23 µm Ra and the Ra/d̄ ordering match.

**Weaknesses.**
1. The PSDs are clipped Gaussians matched to a volume-weighted mean, not
   digitised histograms.
2. The 23 µm and NIST cases are periodic y-slices, 9.6 d̄ and about 10 D50
   wide, not the full 1 mm channel.
3. The heaps are small, about 11 grains tall at 67 µm and 9 at 23 µm. Escano
   does not report heap size.
4. Each heap case is a single run, so there is no seed ensemble.
5. Escano's ± values are within-video fluctuation, not repeatability.
6. The Fig. 8 gate is a self-consistency check, because the wall μ was chosen
   to give the measured value.
7. In `nist_pst_40um`, 2 of the 4200 grains left the domain.
