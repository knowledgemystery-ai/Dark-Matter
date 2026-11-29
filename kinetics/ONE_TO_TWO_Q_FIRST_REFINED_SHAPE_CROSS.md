# Nearly equal total numbers do not imply equal cold shapes at G480 and the taper

Compare the exact 16,000-step [G480](ONE_TO_TWO_Q_FIRST_RECEIVING480.md) and [tapered G285](ONE_TO_TWO_Q_FIRST_TAPERED_FLOW.md) fixed-parent terminal states. They differ by only about .74% in total number. Normalize the shell masses and apply the [support-only CDF calculation](ONE_TO_TWO_Q_FIRST_REFINED_DISTRIBUTION_BOUNDS.md), allowing arbitrary nonnegative mass placement inside each cell. In particular, q=.001 bands still overlap and do not determine the near-peak ordering. But at q=.003 the uniform band is [.97377059,.97378525] and the taper band is [.97398099,.97400629], so the normalized tapered CDF remains strictly greater regardless of placement. Integrated transport envelope bounds are [2.024e−5,1.897e−3] in q units; these are valid but not generally sharp and do not certify which chart is closer to the continuum.

The exact signed local number slopes below q=.003 are **+.40583** (G480) and **+.37815** (taper) on the existing fractional-shell rule, also positive in the direct event test. The [active Gibbs diagnostics](ONE_TO_TWO_Q_FIRST_GIBBS_REFERENCE.md) find only 1.509–1.510% of the initial free-energy gap dissipated. These fixed-parent massless states are neither stationary at the saved time nor the analogue of the [separate negative massive-donor case](ONE_TO_TWO_MASSIVE_DONOR_90_G240.md). This comparison does not locate a future maximum or establish spatial convergence.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_refined_shape_cross.py results |
      cmp - results/one-to-two-q-first-refined-shape-cross-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_refined_shape_cross
