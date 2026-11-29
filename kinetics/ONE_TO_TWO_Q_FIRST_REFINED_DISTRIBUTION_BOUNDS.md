# Compare G360 and the tapered chart without assuming a within-shell profile

The [uniform G360](ONE_TO_TWO_Q_FIRST_RECEIVING360.md) and [tapered G285](ONE_TO_TWO_Q_FIRST_TAPERED_FLOW.md) endpoints have different total masses. Normalize each scalar shell spectrum separately and allow arbitrary nonnegative mass placement inside each reported half-open shell. At any cut the CDF lies between the amounts in entirely included and in intersected cells. This extends the [older support-only cut test](ONE_TO_TWO_Q_FIRST_SUBSHELL_CDF_BOUNDS.md) to a cross-chart distribution comparison.

| q cut | Uniform G360 admissible CDF | Tapered G285 admissible CDF |
|---:|---:|---:|
| .001 | [.532826, .618735] | [.574532, .612251] |
| .0013 | [.893167, .917819] | [.916568, .926283] |
| .002 | [.972049, .972360] | [.973008, .973234] |
| .003 | [.973085, .973103] | [.973981, .974006] |

The apparent increase at q=.001 and .0013 depends on the within-shell shape; the bands overlap. The taper gives robustly higher fractions at q=.002, .003, and .1. In one dimension, the Wasserstein-1 distance of normalized masses is the integral of the absolute CDF difference. Integrating the pointwise gap and the pointwise maximal separation of the two admissible envelopes yields **[.000258626, .00257225]** in q units for any shell-consistent nonnegative placements. These are valid, not necessarily sharp, transport bounds; the positive lower bound shows a difference remains even without a reconstruction. This does not infer which finite chart is closer to the continuum.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_refined_distribution_bounds.py results results |
      cmp - results/one-to-two-q-first-refined-distribution-bounds-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_refined_distribution_bounds
