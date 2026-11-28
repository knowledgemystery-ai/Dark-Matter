# Matched D2/D4/D8 central first momentum

On exactly the already admitted central aperture (qin[3,5]	imes 10^{-6}),
all four gross mean momenta rise on both chart changes. This is a normalized
shape result at a fixed held state, not a statement about the absolute
gross rates. Forward and inverse are separately positive measures. The
raw measure removes only the constant scalar factor on each exact panel.

Before direct replay, endpoint-chord/Jensen bounds from centered scalar
energy proved the upward directions but did not order the step sizes. D2
panel **12**, indexed from zero in the final combined partition, spans
([3.3059994133202632,4.30263074670618]	imes 10^{-6}) and accounts for
about 96% of the D2 interval width. The two original angular/radial meshes
replayed this panel only, independently closing all nine original terms
to about (2.22	imes10^{-16}) before supplying the direct first (q)
moment. Its measured conditional means are (3.85606932567	imes10^{-6})
(forward) and (3.85757146134	imes10^{-6}) (inverse). On each panel the
constant scalar factors cancel in the conditional mean.

The second increase is smaller in all four comparisons. Intervals below
are outward rounded, in (10^{-9}) units of (q); the final column is
the first increase minus the second, calculated within each observed mesh
before taking the two-mesh hull:

| Gross measure | D4−D2 | D8−D4 | First minus second |
|---|---:|---:|---:|
| Weighted forward | [15.663, 18.440] | [12.081, 14.613] | [1.051, 6.358] |
| Weighted inverse | [17.396, 20.163] | [13.829, 16.347] | [1.050, 6.334] |
| Raw forward | [15.154, 17.727] | [10.845, 13.166] | [1.988, 6.881] |
| Raw inverse | [17.366, 19.929] | [13.060, 15.365] | [2.002, 6.868] |

For D4→D8 both between-cell redistribution and within-cell gross mean
changes contribute positively in the symmetric three-cell decomposition;
their relative dominance is not resolved. The smaller second step is
also seen on the disjoint upper aperture, but no limiting spectrum,
spatial convergence rate, full support, or physical bath evolution
follows. The enclosures constrain supported measures with the archived
per-panel moments; the direct panel is observed quadrature, not
a certified continuum-error estimate.

From `kinetics/`, run:
```sh
python -W error early_pole_native_d8_central_direct_q.py results 1
python -W error early_pole_native_d8_central_direct_q.py results 2
python -W error early_pole_native_d8_central_mean_q.py results
python -W error early_pole_native_d8_central_mean_q.py results \
  results/early-pole-native-d2-central-direct-q-mesh{1,2}-2026-11-28.json
python -W error -m unittest test_early_pole_native_d8_central_mean_q
```
