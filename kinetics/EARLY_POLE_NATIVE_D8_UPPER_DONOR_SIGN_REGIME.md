# Exact donor half-lines for the sampled upper D8 number signs

Keep the sampled angular kernel and target occupation unchanged.
Allow only its explicit donor f to vary, with f≥0. The number
factor is nA + f(nS−B). If nS≥B, the positive intercept nA
gives a gain for every such donor. Otherwise there is exactly
one finite per-node cutoff f*=nA/(B−nS): gain below it, equality
at it, loss above it. This is algebra on a given node, not a
resampling of the bath or charged occupancy.

All 78 coarse and all 156 fine previously positive samples stay
positive for every f≥0. The 74 coarse and 148 fine previously
negative samples each have a finite cutoff. Their maximum is
about 7954.1952392 in the original pair, at the first negative
fine q inside panel 176. The independent raised angular orders
confirm no positive-donor root on the left sample and a right-node
cutoff 7954.1952399. In particular, imposing the same artificial
f≥7955 on all examined nodes would preserve the exact sampled
pattern. The previously held donors are much larger than this.
A statement about each observed sample is not a physical f
distribution, population feedback, or a continuum sign claim.

From kinetics/ with the original accepted D8 upper node archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d8_upper_donor_sign_regime.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" \
      "results/early-pole-native-d8-upper-same-q-angle-$d.json" \
      "results/d8-upper-same-q-angle-nodes-$d/" |
      cmp - "results/early-pole-native-d8-upper-donor-sign-regime-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_donor_sign_regime
