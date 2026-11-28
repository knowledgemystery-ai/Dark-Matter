# Separate signed affine and drift checks on the completed fine transfer

Recheck both exact 234-panel packages and retain independent
coefficient extrema on each native panel. Use one held target
occupation of 1e-8. Unlike a comparison of aggregate numerical
tolerances, this construction keeps the paired lower and upper
coefficient combinations independently in the final affine margin.

| Observable | Sign at held 1e-8 | Enclosed neutral target, rounded |
|---|---:|---:|
| Scalar number | loss | 0.0084376769276 |
| Scalar energy | loss | 0.0066420680359 |
| Centered scalar energy | loss | 0.0060167497345 |
| Total charged energy | gain | 0.0027824361415 |
| Charged energy on 154 earlier panels | loss | 0.0810676775287 |
| Charged energy on 80 later panels | gain | 0.0036689598672 |

The outward numerical boxes retain substantially more precision
than the display. The earliest possible neutral interval is for
total charged energy, so the same strict signs hold in the finite
independent coefficient boxes for constant target n down to zero
and up to (but not including) 0.002782436141408373. This is only an
observed paired-mesh test on fixed panels, not an arbitrary
spatial shape, physical population or continuum estimate.

A separate drift diagnostic localizes the existing paired changes;
it does not revise the original 3e-5 acceptance gate. Within each
charged side and each gross/net column, the largest eight panel
changes account for over 99.8% of the observed absolute drift. The
ratio of absolute panel changes to the absolute signed mesh change
is at most 1.025; strong cancellation does not explain the small
observed discrepancy inside these particular groups.

From kinetics/, first reassemble the original exact candidate tar
parts and acceptance receipt as described in
[the completed pair](INDEPENDENT-NATIVE-FINE-THREE-AZIMUTH-COMPLETE-2026-11-28.md).
Then, setting p to that temporary directory and d to 2026-11-28:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error finite_mass_qed_native_transfer_candidate_panel_enclosure.py \
      results results "$p/pair.json" 1e-8 "$p"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "results/native-fine-n34-observed-affine-boxes-$d.json"
    python -W error finite_mass_qed_native_transfer_candidate_drift_localization.py \
      results results "$p/pair.json" "$p"/fine-native-three-node-az34-mesh{1,2}-$d.tar.gz |
      cmp - "results/native-fine-n34-drift-localization-$d.json"
