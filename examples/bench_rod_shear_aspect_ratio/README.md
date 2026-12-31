# Rod-Like Shear Aspect-Ratio Benchmark

This benchmark is a compact replication of the glued-sphere rod trends reported by
Guo, Wassgren, Ketterhagen, Hancock, James, and Curtis, "A numerical study of
granular shear flows of rod-like particles using the discrete element method",
JFM 713 (2012). DIRT runs frictionless glued-sphere rods in a periodic
Lees-Edwards shear cell at fixed equivalent-volume diameter and dilute solid
fraction.

The regression gate checks two dimensionless published trends for elongated rods:
the Bagnold-normalized pressure `p/(rho d_v^2 gamma_dot^2)` and shear stress
`|sigma_xy|/(rho d_v^2 gamma_dot^2)` decrease as aspect ratio increases in the
dilute regime. The apparent friction panel overlays an approximate,
self-digitized trace from Guo et al. Fig. 18 for glued-sphere rods near
`nu = 0.05`; it is shown as context with the measured long-axis alignment.

```bash
python3 examples/bench_rod_shear_aspect_ratio/sweep.py
```

![Rod shear aspect-ratio trends](plots/rod_shear_aspect_ratio.png)

*DIRT glued-sphere rod shear compared with Guo et al. (2012) trends. Latest run:
PASS for decreasing dilute Bagnold-normalized pressure and shear stress with
aspect ratio for elongated rods. This PASS is under review, see below; the point at
aspect ratio 6 has 13 of 19 rods.*

**This run does not test contacts.** No two rods collide in it: the output is byte-identical
with `restitution = 0.1` instead of `0.9`, and with `youngs_mod = 1.0e5` instead of `8.7e7`.
The stresses are only those of the moving rods, so the PASS is no evidence for the collisional
trends of Guo et al.

**The recorded PASS is under review.** The case with aspect ratio 6 holds only 13 of the 19
requested rods, because no more fit into its insertion region. Its solid fraction is 0.0068 instead
of 0.0100, which the check (0.006 to 0.014) accepts. Scaled to 19 rods, its pressure would be
0.0182, above the 0.0154 at aspect ratio 4, and the pressure check would probably fail.

A trial with five seeds for each aspect ratio, not part of the record, gives (mean ± standard
deviation):

| Aspect ratio | Rods | Pressure, region as recorded | Rods | Pressure, region = whole box |
|---|---|---|---|---|
| 2 | 19 | 0.0203 ± 0.0021 | 19 | 0.0317 ± 0.0045 |
| 4 | 19 | 0.0175 ± 0.0017 | 19 | 0.0294 ± 0.0056 |
| 6 | 11–13 | 0.0117 ± 0.0008 | 19 | 0.0323 ± 0.0026 |

With all 19 rods the pressure does not fall with the aspect ratio. The recorded trend comes from the
insertion region, which is narrower for longer rods. The rods start without a shear velocity and do
not get one, because they do not collide, but the stress is computed from their velocity relative
to a full shear profile. It therefore measures how far apart in y they were inserted: spheres in the
regions of aspect ratio 2, 4 and 6 give 0.0183, 0.0154 and 0.0124 as well. The shear stress varies
between seeds by about as much as its value, and fell in one of the five seed sets.
