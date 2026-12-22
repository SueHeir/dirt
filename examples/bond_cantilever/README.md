# BPM cantilever test — `[[freeze]]` rigid anchor

A 10-sphere bonded chain anchored at one end by `[[freeze]]` bends under its
own weight and settles toward the uniform-load cantilever deflection predicted
by beam theory. This exercises the exact failure mode the user's team hit:
a frozen anchor whose neighbour is loaded transversely — bond shear
produces a lever-arm torque that (with wrong sign conventions) created
explosive feedback.

Fixes that keep this example stable:

1. **`[[freeze]]`** — full immobilization. Every step at `PostForce` it zeros
   `vel, force` (on `Atom`) AND `omega, torque, ang_mom` (on `DemAtom`). With
   velocity held at zero the anchor never drifts; with rotation zeroed it never
   spins. The rotation part is essential: without it, bond shear on the anchor's
   neighbour creates a lever-arm torque that rotates the anchor, which creates
   more shear velocity → positive feedback (and the whole chain swings about a
   free-spinning anchor). *(For a translation-only constraint that leaves
   rotation free — restoring a captured position every step — SOIL's `[[pin]]`
   fix is the counterpart.)*
2. **Bond force sign correction** — shear, twist, and bending moments
   were inverted in the applied sign. Fixed to match the Fortran BPM
   reference: `F_t = K_t·Δs + γ·v_t` applied as `+F_t` on atom *i*
   (lower tag) and `−F_t` on atom *j*. Same convention for `M_tor` and
   `M_bend`. This damps relative motion instead of amplifying it.
3. **Extended `ghost_cutoff`** (from the MPI fix) — unrelated to the anchor
   blowup but still needed for bonds that span rank boundaries.

## Setup

- 10 glass-like spheres, radius 1 mm, spaced 2 mm on the x-axis
- Left end (tag 0) at `x = 0` in the `"anchor"` group, immobilized via `[[freeze]]`
- `E = 1 GPa`, `G = 400 MPa`, bond radius = particle radius
- Critical damping (`β = 1.0`) on all four bond channels
- Gravity `g = −9.81 m/s²` in `z`
- `dt = 1 × 10⁻⁷ s`, 100 000 steps (10 ms) — about six periods, not enough to settle

## Run

```bash
cargo run --release --example bond_cantilever --no-default-features \
    --features precision-double -- examples/bond_cantilever/config.toml
```

To regenerate the validation figure from the example output:

```bash
source ~/projects/.build-env
$BENCH_PYTHON examples/bond_cantilever/sweep.py
```

Every 1 000 steps the recorder writes `data/cantilever.csv`; every 10 000
steps it prints a running summary:

```
  step   90000  tip_z=-1.572e-6  max_strain=1.931e-11  bonds=9  missing=0  OK
```

## Status: not validated by the current gate

The earlier agreement (0.61%) is withdrawn: the wrong particle was held. A bug in
static groups held the second bead instead of the first, and the check read one sample
of an oscillating tip. With the first bead held, the last sample of the 10 ms run is
65% from the reference, so `sweep.py` reports FAIL:

| quantity                 | measured         | reference                             |
|--------------------------|------------------|---------------------------------------|
| last tip sample, 9.9 ms  | `-3.35 × 10⁻⁷ m` | `-9.54 × 10⁻⁷ m` (`δ = q·L⁴ / (8·E·I)`) |
| tip after 400 ms         | `-9.923 × 10⁻⁷ m` | `-9.888 × 10⁻⁷ m` (point loads)       |
| bond count (per step)    | 9                | 9 (10 atoms, 9 bonds)                 |
| missing-partner skips    | 0                | 0                                     |

Run for 400 ms, the tip settles within 0.4% of the point-load beam value, which puts the
bead weights on beads 1 to 9. The check needs a settled run and that reference.

![Tip deflection vs Euler-Bernoulli beam theory](plots/tip_deflection_vs_beam.png)

*Tip deflection over the 10 ms run with the first bead held, against the
uniform-load reference. Latest run: FAIL, 64.9 % at the last sample; the tip is still
oscillating.*

The tip stays bounded, with no bond breaks and no partner skips.

### Proposed gate, not implemented

1. Run 250 ms. Every sample after about 210 ms is within 0.1% of the settled value.
2. Require the peak-to-peak tip motion over the last two periods (1.67 ms each) to be
   below 1% of its mean.
3. Require that mean to be within 1% of `-9.888 × 10⁻⁷ m`.
4. Require bead 0 not to have moved and bead 1 to have moved, with 9 bonds and no
   missing partners.
