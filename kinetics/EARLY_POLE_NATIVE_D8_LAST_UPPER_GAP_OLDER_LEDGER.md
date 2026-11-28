# Exact D2/D4 reference rates on the final upper gap

The interval [1e-5, 1.0689130895889085e-5] is unmeasured on D8.
The older D2/D4 stock charts already contain complete paths of two
and six panels, respectively, on each admitted mesh. Rebuild those
paths with the archived patches, check their exact geometry and
hashes, and compare positively weighted and scalar-unweighted
arrays. Do not compute any new integration nodes.

The original 6e-5 paired panel and aggregate checks pass; the
largest observed component difference is 2.01e-13. The lower and
upper held sign bounds use independent minima and maxima across
both meshes at each retained panel. At the common held finite scalar
occupation, all three moments are losses on both charts.

| Number observable on this gap | Native scalar weighted | Scalar factors removed |
|---|---:|---:|
| D4/D2 forward coefficient | 0.100237 | 0.088711 |
| D4/D2 inverse coefficient | 0.081612 | 0.072228 |
| D4 minus D2 mean q, forward | [1.381, 3.499]e-9 | [1.381, 3.499]e-9 |
| D4 minus D2 mean q, inverse | [1.491, 3.608]e-9 | [1.491, 3.608]e-9 |

The native weighted net number is about -1.70638e-22 on D2 and
-3.31183e-24 on D4. The normalized gross conditional mean bounds
come from the exact panel support and archived centered energy
using concavity, not from an assumed intrapanel shape. As stored on
these charts the forward and inverse mean-q differences are
strictly positive, but this is neither a D8 prediction nor a
whole-interval or continuum result.

Reproduce from kinetics/ with the original accepted archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error early_pole_native_d8_last_upper_gap_older_ledger.py results |
      cmp - results/early-pole-native-d8-last-upper-gap-older-ledger-2026-11-28.json
    python -W error -m unittest test_early_pole_native_d8_last_upper_gap_older_ledger
