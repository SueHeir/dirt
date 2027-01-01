# bench_lpbf_recoating — metal LPBF powder-bed blade recoating

Two open experimental references for blade spreading of stainless-steel LPBF
powder, run 1:1 in particle size, density, blade speed and gap:

1. **Escano et al. (2018)**, *"Revealing particle-scale powder spreading dynamics
   in powder-bed-based additive manufacturing process by high-speed x-ray
   imaging"*, *Sci. Rep.* **8**:15079, DOI `10.1038/s41598-018-33376-0`
   (open access, PMC6180046). Every number below was checked against the
   full text.
   - 316L gas-atomised powder, average diameters **67 µm** and **23 µm**
     (Fig. 1b,c; "generated based on volumetric percentage").
   - Aluminium wiper blade at **11.5 mm/s** over an aluminium substrate,
     high-density-graphite side walls; bed 1 mm wide, 5 mm long; layer
     80–160 µm.
   - Dynamic angle of repose (Fig. 3): **36 ± 2°** (67 µm, range 34–37°),
     **45 ± 4°** (23 µm, range 41–48°).
   - Slope surface roughness Ra (Fig. 4): **38 ± 11 µm** (67 µm),
     **20 ± 6 µm** (23 µm).
   - Slope surface flow speed (Fig. 5): **77 ± 7 mm/s** (67 µm, range 70–84),
     **50 ± 14 mm/s** (23 µm, range 36–64).
   - Powder-cluster speed on the 67 µm slope (Fig. 6): cluster A
     **73 ± 23 mm/s**, cluster B **67 ± 15 mm/s**.
   - Boundary friction (Fig. 8): a = −2.5 m/s² on aluminium (μ = 0.25),
     a = −1.8 m/s² on graphite (μ = 0.18).
   - The ± values are the SD of the frame-to-frame fluctuation in the x-ray
     video, not run-to-run repeatability.

2. **Whiting et al. (2023)**, *"Powder Spreading Testbed for Studying the
   Powder Spreading Process in Powder Bed Fusion Machines"*,
   **NIST AMS 100-56**, DOI `10.6028/NIST.AMS.100-56`.
   - Sec. 3: coarse stainless-steel feedstock, **D50 = 38.4 µm**, blade at
     **60 mm/s**, **40 µm** layer over previously spread powder; particle
     tracking gives lab-frame and blade-frame velocity fields (Figs. 10–11).
   - **The report contains no quantitative layer density, PSD shift or
     velocity magnitude.** Sec. 4 describes measurement methods only, and
     Figs. 10–11 are colour maps with no tabulated values. The only checkable
     statement is qualitative (Sec. 3): *"the fastest flow response occurs
     several layers above the spread layer and also along the recoater blade
     wall and the heap incline"*. The 100 µm case is a comparison gap of our
     own choosing, not a NIST operating point.

## Cases

| Case | What | N | Domain | dt | Settle / spread |
|---|---|---|---|---|---|
| `escano_fig8_al`, `escano_fig8_gr` | one 67 µm sphere sliding at 0.08 m/s on Al / graphite | 1 | — | 5e-7 s | 0.05 ms / 6 ms |
| `escano_67um` | 67 µm 316L, 11.5 mm/s, 120 µm gap | 4500 | full 1.0 mm graphite-walled channel, x ≤ 7 mm | 5e-7 s | 80 ms / 200 ms |
| `escano_23um` | 23 µm 316L, 11.5 mm/s, 80 µm gap | 5500 | periodic y-slice 0.22 mm (≈ 9.6 d̄), x ≤ 4.5 mm | 2e-7 s | 60 ms / 120 ms |
| `nist_pst_40um` | D50 38.4 µm, 60 mm/s, 40 µm gap over a pinned rough monolayer | 4200 free + pinned bed | periodic y-slice 0.40 mm, x ≤ 6 mm | 3.5e-7 s | 70 ms / 49 ms |
| `nist_pst_100um` | same feedstock, 100 µm gap over the smooth plate | 4200 | periodic y-slice 0.40 mm, x ≤ 6 mm | 3.5e-7 s | 70 ms / 49 ms |

**Contact model.** Hertz–Mindlin (`contact_model = "hertz"`, E = 1e7 Pa softened,
ν = 0.30, e = 0.50, μ_pp = 0.50), full hysteretic JKR
(`adhesion_model = "jkr_full"`, γ = 1e-4 J/m²) and Ai et al. (2011) Type-C rolling
resistance (`rolling_model = "type_c"`, μ_r = 0.05, η_r = 0.30). With DIRT's
pull-off law F_c = 1.5 π w R* and geometric-mean mixing, γ = 1e-4 J/m² gives a
gravitational Bond number F_c/mg ≈ 0.64 at 67 µm and ≈ 5.4 at 23 µm. Walls have
γ = 0, so there is no wall adhesion. They have no Type-C rolling either: against a
wall the rolling torque is constant (`wall_model_fallback = true`). **Only the two wall friction coefficients
come from Escano (Fig. 8).** E, e, μ_pp, μ_r and γ are not from either source
and were not calibrated against the targets. Each heap case was run once with
these values.

**Blade.** A C¹-smooth rigid flat-front blade made of a vertical front plane
(`blade_front`), a horizontal bottom plane (`blade_bottom`) and a tangent
leading-edge cylinder (`blade_edge`), translated at constant speed and kept in
sync by `sync_blade_geometry`.

**Initial heap.** The charge is packed by random sequential addition as a wedge
with an 80° front face. It compacts under gravity, with velocity damping for
the first ~2/3 of settling, and avalanches to its own repose angle before the
blade starts. The kinetic energy at blade start is written to
`results/summary.json` (`ke_at_spread_start_J`). An earlier version used a
vertical block held by a front dam that was released when the blade started.
That produced a ~20° dam-break runout which the 2.3 mm blade stroke never
rebuilt, so the "dynamic angle of repose" was measuring the collapse, not the
spreading.

## Observables (sweep.py)

- **Dynamic AoR / Ra.** For each snapshot (every 5 ms for 67 µm), the upper
  free surface z_top(x) in front of the blade is taken as the per-bin maximum of
  z + r (bin width 1.4 d̄). It is cut between 15% and 88% of the crest height
  and fitted with a line. α = atan(−slope). Ra is the mean perpendicular
  deviation of the binned profile from the fit. The time-mean is taken over the
  window given in `evaluate_and_plot`.
- **Slope surface flow speed.** Mean |v| of the 12 fastest downslope-moving
  particles within 1.5 d̄ of the fitted surface. This is a proxy for Escano's
  tracked surface particles.
- **Cluster speed.** Mean |v| of contacting groups (≥ 3 particles) among those
  surface particles.
- **NIST flow structure.** Lab-frame velocities are binned on a blade-relative
  grid over 12–42 ms. The check is whether the speed maximum lies in front of
  the blade and at least gap + 2·D50 above the substrate or bed top.

## Pass bands

One rule for every Escano heap observable: **PASS iff the DIRT time-mean lies
within the Escano mean ± 2 × Escano's reported SD.** For the cluster speed the
reference is the tighter cluster B (67 ± 15 mm/s → [37, 97] mm/s). The Fig. 8
check is verification only: the wall μ parameters were chosen so the mixed
value equals Escano's measurement. It passes if the measured −a/g is within 5%
of 0.25 and 0.18. The NIST spread-layer solid fraction and PSD shift are
reported as **WITHHELD**, because the source has no number to compare against.

## How to run

```bash
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py generate   # CSVs + per-case TOMLs in out/
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py run [case] # local build + run
uv run --with numpy --with matplotlib python3 examples/bench_lpbf_recoating/sweep.py graph      # analyse, gate, plot
```

**Where the committed results came from.** Each case was built with
`--no-default-features --features precision-double`.

- All cases except `nist_pst_40um` ran as separate `mac-run` jobs on the Mac
  minis (macos-arm64-a and macos-arm64-b, aarch64-apple-darwin), each in its own scratch
  directory, because concurrent `mac-run` syncs share one remote tree with
  `rsync --delete`.
- `nist_pst_40um` waited about 70 minutes for a Mac slot and was then run on
  linux-x86_64 (x86_64-linux, local `build` queue). It took 797 s of wall
  time there.
- `sweep.py graph` was then run locally on the pulled snapshots.

**December 2026 re-run.** The Fig. 8, 67 µm and NIST cases were repeated on x86_64 after
the contact-history fix; their numbers are in `results/summary_rerun.json`. The 23 µm heap
and the sensitivity cases were not repeated. `results/summary.json` and the three
`escano_*.png` figures are the older complete run; `nist_pst_flow_and_layer.png` is the
re-run. No verdict changed.

`out/` and `data/` are git-ignored. The gate table and every number is in
`results/summary.json`, the plots are in `plots/`, and the discussion is in
`examples/VALIDATION.md` (§ `bench_lpbf_recoating`).

## Sensitivity runs (not gated)

`escano_67um_mur020` (μ_r = 0.20) and `escano_67um_gamma1e3` (γ = 1e-3 J/m²,
Bo_g ≈ 6.4) reuse the `escano_67um` packing with one parameter changed. They
show which uncalibrated contact parameter moves the repose angle. They are not
a calibration and no gate uses them. Generate them with
`sweep.py generate escano_67um_mur020 escano_67um_gamma1e3`.

## Known caveats

- The PSDs are clipped Gaussians matched to Escano's *volume-weighted* mean
  (the paper's Fig. 1 is "based on volumetric percentage"), not digitised
  histograms. For NIST, D50 = 38.4 µm is matched as a volume-weighted mean. The
  `d50_*` fields in `summary.json` are number-weighted medians, about 33 µm.
- At the end of `nist_pst_40um`, 2 of the 4200 free grains had left the
  domain (N = 4198).
- The upper-envelope surface is taken over the full channel width, the same
  way a through-thickness x-ray projection sees it. A single y-slice would read
  lower.
