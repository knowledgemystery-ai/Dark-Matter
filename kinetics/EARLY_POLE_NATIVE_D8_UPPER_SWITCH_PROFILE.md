# Sampled switch count is more sensitive than the integrated upper D8 sign

Keep both complete upper D8 angular and radial ledgers fixed. At
each sampled q let T=fB/(F+fS). The number sign is the sign of
n(q)−T, multiplied by a positive angular and radial prefactor.
This test varies only the chosen held target profile n(q).

For i<j, a loss at i followed by a gain at j is impossible
unless a relative amplitude tube about n0 reaches both T_i and
T_j in the corresponding directions. The sharp infimum is

    min_(i<j) max(0, 1−T_i/n0, T_j/n0−1).

Enumerate every pair using exact rationals. The infima are about
0.09884295% (coarse) and 0.06559161% (fine). Strict reversal
requires exceeding the relevant infimum. A single common C¹
piecewise cubic smoothstep profile with ±0.1% amplitude,
tabulated by exact knots in the result, gives exactly three
sampled switches on both meshes instead of one. It keeps the
integrated losses near −5.6900e-24, within 1e-5 relatively of
both original losses.

For arbitrary independent nodal perturbations, the worst total
number net occurs when every node's target is at its upper limit
because its linear multiplier is positive. The whole upper loss
remains strictly negative below about ±2.29510738% on each mesh.
The integrated sign is therefore much less sensitive to this
class of changes than the number of sampled switches.

A sufficient condition in the other direction: an upper bound of
6.87e-5 on each upward sampled profile secant makes n−T strictly
decrease along the two sampled paths. A ±2% amplitude tube keeps
the first sample a gain and the last a loss. There is then exactly
one sampled gain-to-loss switch, allowing at most one zero sample.
No physical profile, continuum zero or density between samples is
inferred. All statements use the previously accepted mesh-specific
nodes and frozen kernels, not assumptions about angular error.

From kinetics/ with the original paired upper archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d8_upper_switch_profile.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" |
      cmp - "results/early-pole-native-d8-upper-switch-profile-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_switch_profile
