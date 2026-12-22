# bench_potyondy_cundall_bpm — Potyondy-Cundall BPM rock compression

This benchmark runs a small DIRT bonded-particle compression specimen and
compares its normalized stress-strain response, peak strength, failure strain,
and bond-break progression with Potyondy & Cundall's Lac du Bonnet granite
BPM calibration.

## Status: WITHHELD

The earlier PASS (198.44 MPa, 0.997 `q_u`, 71 broken bonds) is withdrawn: the wrong
particles were held. A bug in static groups made the platens grip the left and right
sides of the specimen instead of its bottom and top. With the correct rows gripped, all
three gates fail:

| Gate | Requirement | Latest run |
|---|---|---|
| Peak strength | within 12% of 199.1 MPa | 378.23 MPa (1.900): FAIL |
| Failure strain | within 18% of 0.00281 | 0.00461, end of the run (1.642): FAIL |
| Bond breaks | at least 20 | 0: FAIL |

DIRT's platen force agrees with an independent static solution of the bonded lattice
to 0.1%, so the specimen is at fault, not the solver:

- It is too strong. Its first bond would break at a strain of about 0.0057, twice the
  target.
- It is too stiff. Its slope is about 93 GPa by platen force, not 70.9 GPa.
- The stress recorder omits bond shear and reads about 11% below the platen force.

The specimen generator lives in this example, but loading and damage are a
normal DIRT run: particles are inserted from a generated CSV, `DemBondPlugin`
auto-bonds the lattice, `[[move_linear]]` drives the top platen, and
`CombinedStress` removes bonds during the simulation. The recorder reconstructs
axial stress from the live crossing bonds and writes the actual broken-bond
locations.

## Run

```bash
python3 examples/bench_potyondy_cundall_bpm/sweep.py
```

The committed target file,
`data/potyondy_cundall_2004_fig8a_digitized.csv`, is an approximate
normalization of Potyondy & Cundall (2004) Fig. 8(a), low-confinement PFC2D
Lac du Bonnet granite, using Table 2's PFC2D `q_u = 199.1 MPa` and
`E = 70.9 GPa` (`q_u/E = 0.00281`) as the peak stress and strain scales. The
single-layer specimen uses an effective quasi-2D thickness.

**Gate:** normalized peak strength must be within 12% of Table 2 PFC2D `q_u`,
peak/failure strain must be within 18% of `q_u/E`, and the run must produce a
near-peak-to-post-peak bond-break progression with at least 20 broken bonds.

![Stress-strain and crack progression](plots/stress_strain_and_cracks.png)

*DIRT live BPM stress-strain curve against the digitized Potyondy-Cundall
Fig. 8(a) target. Latest run, with the correct rows gripped: FAIL, 378.23 MPa
(1.90 `q_u`) at the end of the run and no broken bonds. The CSV files in `data/`
are from the same run.*

## Reference

Potyondy, D. O. & Cundall, P. A. (2004). "A bonded-particle model for rock."
*International Journal of Rock Mechanics and Mining Sciences*, 41(8),
1329-1364. Table 2 reports the Lac du Bonnet PFC2D model macroproperties used
here (`E = 70.9 GPa`, `q_u = 199.1 MPa`), and Fig. 8(a) shows the biaxial
stress-strain response and post-peak damage patterns used for the normalized
curve target.
