# Affine-in-q² profiles have stronger held ordering than arbitrary intrabin shapes

Use the [13 exact shared intervals](EARLY_POLE_NATIVE_COLD_COMMON_PROFILE_ORDER.md). In each one, the same test occupation on both charts is nonnegative and affine in (q^2); the two endpoint values can be chosen independently and can include zero. Treat each band as a nonnegative combination of the rising basis (r=(q^2-A^2)/(H^2-A^2)) and falling basis (1-r). At a panel's fixed mass, use (x=E-m) and rewrite (q^2-A^2=(x-x_A)(2m+x+x_A)). Its product with (1,m+x,x) is convex at (xge x_A). The saved mass and centered-energy mean then give Jensen and chord bounds for the rising basis; subtract those bounds in reverse order for the falling basis. Enclose positive forward and inverse contributions separately before subtracting them. No assumption about pointwise slope sign is required for these bounds.

| Held moment | Result |
|---|---|
| Number | D2's normalized gain bounded by 0.975421133 × D4's, for every nonnegative affine profile |
| Full scalar energy | Corresponding ratio 0.975421600, unrestricted affine contrast |
| Centered scalar energy | Uniform sufficient contrasts 1.045824 for rising and 1.067400 for falling ramps; both safe at 1.04582 |

The sufficient centered bound allows **4.58% maximum/minimum variation within each interval**, versus about 0.152% when allowing arbitrary within-interval shapes instead of ramps. Independently scaled intervals are still allowed. The bound uses the guaranteed gap from a flat component plus the adverse worst-case gap of a ramp; it is sufficient, not a measured physical threshold.

For large centered ramps the archived moments alone do not decide the comparison. In an explicit **moment-compatible synthetic witness**, put each affected positive D2 slope mass at its saved mean (x), and each D4 slope mass on its panel's two endpoints with weights preserving that same first (x) moment. Take independent positive inverse masses with their own moments and define forward as slope plus inverse. This realizes the number, total-energy and centered-energy ledgers. For (n=1.9(1-r)) in the second interval and zero elsewhere, this constructed centered net/gross inverse is (+0.0519954) on D2 and (-0.0463363) on D4 on both saved meshes. The synthetic distributions are not the measured quadrature or a physical trajectory. No claim about unrestricted actual centered kernels, arbitrary subinterval shapes, or D8 follows.

```bash
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest test_early_pole_native_cold_common_q2_ramp
d=2026-11-28
python -W error early_pole_native_cold_common_q2_ramp.py results |
  cmp - "results/early-pole-native-cold-common-q2-ramp-$d.json"
```
