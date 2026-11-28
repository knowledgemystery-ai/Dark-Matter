# Explicit scalar-weight donor contrast on the completed upper aperture

Follow the exact central and middle scalar-only comparisons using
the separately admitted upper aperture,
q=[1.0689130895889085 × 10⁻⁵, 1.5 × 10⁻⁵].
Do not fill the gap to either lower aperture or switch to a raw
value when reporting a weighted ratio.

Swap only explicit scalar factors in the same exact bins while
holding each charged kernel fixed. Average the two orders of
kernel and donor replacement in log space. All native/raw control
totals independently match their archived accepted envelopes.

The multiplicative explicit-factor component for D8/D4 weighted
gross number is 1.06188677 forward and 1.06188701 inverse.
It therefore offsets part of the decrease rather than causing it,
as in the middle (factors about 1.04302), opposite the central
comparison (about 0.9921 and 0.9922). Weighted upper gross rates
still fall to 0.29878011 and 0.26949593 of D4. Full and centered
scalar energy have the same qualitative result. The paired chart
cross agrees to 1.564 × 10⁻¹³ relative. This algebraic contrast is
not a causal decomposition of the physical reaction or a claim
about the unmeasured spectra.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d8_upper_scalar_cross.py results |
      cmp - "results/early-pole-native-d8-upper-scalar-cross-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_scalar_cross
