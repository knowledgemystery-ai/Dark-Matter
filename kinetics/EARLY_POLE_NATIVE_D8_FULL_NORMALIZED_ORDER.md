# Shared-profile ordering on the complete finite [3,15] range

Use the same five independently admitted q intervals, both original
panel ledgers, and the accepted whole-window receipt. Normalize each
chart and each admitted moment by its **own** positive whole-window
inverse coefficient B_all. The normalized affine net for a common
constant-in-band profile is Σ n_j D_j/B_all − 1. Take the paired
panel extrema first and normalize with the opposite denominator
endpoint. No choice of occupation changes these fixed kernels.

| Older/newer | Moment | Upper ratio of normalized gains | Sufficient in-band max/min limit |
|---|---|---:|---:|
| D2/D4 | Number | 0.795111 | 1.257686 |
| D4/D8 | Number | 0.872785 | 1.145758 |
| D4/D8 | Scalar energy | 0.872785 | 1.145758 |
| D4/D8 | Centered scalar energy | 0.878605 | 1.138168 |

The bounds are rounded conservatively in the table; exact fractions
are retained. For each nonzero nonnegative common profile that is
constant in each of the five bands, these ratios order the weighted
normalized gain and net. The identically zero profile has equal
normalized net −1 in all charts. Absolute gross rates need not follow
this normalized ordering.

The within-band result allows different sampled values, rather than
assuming a constant. Bound the positive gross forward and inverse
measures separately. For each band let m and C m be lower and upper
limits for its sampled values, or let the band be identically zero.
Divide each gross measure by its own chart's whole inverse. Then the
older gain is bounded above by m(C F_old_upper − B_old_lower) and the
newer gain below by m(F_new_lower − C B_new_upper). The exact sample
boxes and positivity checks give the listed sufficient limits. At
max/min 1.10 the D4 net is at most −3.9937%, −3.9937% or −3.3534% of
its own whole inverse whenever the corresponding D8 net is nonpositive.

Removing the original finite scalar occupation weights breaks the
ordering. The same central-only raw target n=6.1705004813e-7 gives
D4 normalized net +0.1206781162 and D8 −0.09721473423, with the other
four band values set to zero. Both raw components are reconstructed
from the original paired panel records, not from an absolute-rate
comparison or a physical donor replacement.

This is a finite sampled held comparison on [3,15] × 10⁻⁶ only, not
a statement about D2 energy, a distribution inferred from evolution,
other q support, angular or spatial convergence, or the continuum
between samples.

Use the same inputs and restore procedure as for
[the complete held corridor](EARLY_POLE_NATIVE_D8_FULL_HELD_CORRIDOR.md),
with its exact receipt added before the other arguments:

    python -W error early_pole_native_d8_full_normalized_order.py \
      "$full_held_corridor" "$upper_results" "$lower_results" "$high_results" \
      "$middle_restored" "$middle_core" "$eight_collected" "$high_collected" \
      "$high_canary_parent" "$complete_join" "$earlier_affine_receipt" |
      cmp - results/early-pole-native-d8-full-normalized-order-2026-11-28.json
    python -W error -m unittest test_early_pole_native_d8_full_normalized_order
