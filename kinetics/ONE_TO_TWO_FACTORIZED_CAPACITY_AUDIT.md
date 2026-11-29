# Factor capacity-step deposition without changing the event rule

The conservative stage creates four paired subentries by multiplying a two-node scalar stencil and a two-node fermion stencil. For total scalar deposition, summing over its paired fermion weights gives one; for total fermion deposition, the reverse is true. The outgoing bound for an event is the minimum over its active scalar and fermion nodes, which can be computed as two separate minima. The forward bound retains only the two active fermion nodes. Zero-weight stencils are excluded, and active Cartesian products are checked against underflow before a step.

This factorization does not change the real-arithmetic event rule. It does change the ordering of floating-point accumulation, so bitwise identity is not expected. The candidate is standalone: it does not replace the solver used for any existing results.

- Five one-step fixtures on each q/E and split-angle geometry cover empty scalar input, two exact archived scalar/fermion states and heavily capacity-limited fixtures. The largest scaled state difference is 2.3e−13; two heavily limited fixtures remove more than 99.9% of gross activity.
- Four 384-step continuations start at archived .01 and .02 states in the two geometries. Relative differences in generated increments and scaled occupations are below 8e−16. Paired number and independent source energy close in both implementations.
- A brief same-state cloud timing spot check suggested about 1.4× and 1.8× speedup for the two studied geometries. Timing varies with load; this is not an end-to-end throughput claim or a substitute for replications.

This is a numerical implementation check, not evidence of receiving-grid convergence. For a future resolution run, first compare against a complete archived endpoint without changing the experimental grid.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_factorized_capacity_audit.py results |
      cmp - results/one-to-two-factorized-capacity-audit-2026-11-29.json
    python -W error -m unittest test_one_to_two_factorized_capacity_audit
    # optional, elapsed timing is deliberately not in the deterministic receipt
    python -W error one_to_two_factorized_capacity_audit.py results --timing
