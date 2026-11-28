# D4's integrated loss above 8e-6 still begins with three gaining panels

Join the two already accepted old paired D2 and D4 panels on
[5e-6,8e-6] and [8e-6,1e-5] without any new quadrature or segment
splitting. Require each held weighted moment to reclose its
corresponding archived aperture summary. Use independent exact
binary coefficient extrema for the two meshes in every panel.

D2 loses in all 17 panels. In D4 the original middle 24 panels
and the first 3 panels above 8e-6 give gains. The remaining 14
panels lose, for each of number, scalar energy, and centered
scalar energy. The observed gain/loss boundary between complete
panels is q=8.234523918584622e-6. Both adjacent panels are in
scalar bin 24. For all three moments they preserve their opposite
signs when the common constant target is strictly between
approximately 2.5759173326366794e-9 and 2.5952734015801905e-9.

This is an interval decomposition of the accepted D4 chart,
not a pointwise root. It is distinct from the newer D8 [8e-6,1e-5]
sample path, whose original saved conclusive number signs are
all gains at the same target. Neither chart establishes an
evolved population or continuum convergence.

From kinetics/ with the prior exact aperture receipts:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d4_adjacent_eight_change.py results \
      "results/early-pole-native-d8-8to10-joined-companion-$d.json" |
      cmp - "results/early-pole-native-d4-adjacent-eight-change-$d.json"
    python -W error -m unittest test_early_pole_native_d4_adjacent_eight_change
