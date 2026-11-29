# Cross the receiving resolution and q/E partition at the late fixed-bath clock

The [original G150, G180 and G240 comparison](ONE_TO_TWO_Q_FIRST_RECEIVING_FLOW.md) tied q/E quadrature partitions to each receiving chart. The [fixed-node static diagnostic](ONE_TO_TWO_Q_FIRST_FROZEN_NODE_PROBE.md) separated those effects only at the frozen initial state. This finite control deposits the exact 81,046-node G240 order-two quadrature onto G150 and retains the original bath, ξ=.99 donor temperature, conservative capacity event rule, .02 clock, and paired 8,000 and 16,000 steps.

There are two controlled differences: compare the new G150 result to the original G150 trajectory to vary event quadrature only, and compare it to the original G240 trajectory to vary the receiving representation with unchanged moments and event quadrature. The latter includes interpolation and reconstruction of the common FD profile. Both comparisons are within this numerical setup, not a universal continuum decomposition.

At 16,000 steps, the crossed result is `N/T³=.005105942386`. Changing event partition alone at G150 raises the original .005098425902 by **0.1474%**. At identical G240 event nodes, changing G240 to G150 lowers the original .007802414900 by **34.5595%**. Doubling the timestep count changes the crossed number by only 1.980e−6 relative. Thus the receiving representation accounts for most of the measured discrepancy in this particular crossed comparison.

Digest, quantum/capacity gates, scalar number, paired fermion increment, and independent source-energy checks are verified from the two raw traces. Fractional CDF comparisons are descriptive rather than sub-shell reconstruction; see [support-only CDF bounds](ONE_TO_TWO_Q_FIRST_SUBSHELL_CDF_BOUNDS.md).

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    old=2026-11-28
    now=2026-11-29
    python -W error one_to_two_q_first_grid_followup_receipt.py fixed \
      "results/q-first-receiving-fixed-$now" \
      "results/one-to-two-q-first-receiving-flow-$old.json" \
      "results/one-to-two-q-first-frozen-node-probe-$old.json" --packed |
      cmp - "results/one-to-two-q-first-receiving-fixed-$now.json"
