# Exact geometric occupation balance does not restore the sampled switch count

The previous common ±0.1% smooth perturbation gave three gain/loss
switches on both archived upper D8 meshes instead of one. Its
geometric q²-weighted occupation moment changes slightly. To test
whether that is necessary, add a second compact cubic smoothstep
bump, far from the original reversal, with knots at q=(1.32,1.35,1.38)e-5
and ordinates (0,1,0). Take its signed amplitude from the exact
ratio of polynomial integrals so that ∫q² δn(q)dq=0 across the
original upper aperture.

The added fractional amplitude is −7.404013e-7. The supports do
not overlap, so the common profile is C¹ and its maximum relative
amplitude is still 0.1%. The q²-weighted occupation balance holds
as an exact polynomial identity in this chosen finite support.
Both complete original ledgers replay and still give exactly
three sampled switches. The conserved witness gives upper number
nets about −5.69003682e-24 and −5.69005313e-24, versus −5.69007353e-24
unperturbed; neither total changes sign.

This tests a chosen geometric occupation moment over one aperture.
It does not measure an evolved population, conserve all physical
moments or infer a continuum sign diagram. The underlying angular
and radial kernel nodes are unchanged.

From kinetics/ with the full original upper archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d8_upper_balanced_smooth_switch.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" \
      "results/early-pole-native-d8-upper-switch-profile-$d.json" |
      cmp - "results/early-pole-native-d8-upper-balanced-smooth-switch-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_balanced_smooth_switch
