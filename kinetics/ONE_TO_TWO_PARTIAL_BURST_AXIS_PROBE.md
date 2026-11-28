# Which resolution changes the near-equal-temperature partial burst?

In the [fixed-bath seeded exercise](ONE_TO_TWO_PARTIAL_BURST_FIXED_BATH.md), ξ=0.99 is not momentum-grid converged. Keep the same original rule and all but one numerical setting at the finest original configuration (180 daughter shells, 240 mother points, 120 decay angles). At tΓ=0.03 the six actual stimulated runs give:

| Changed setting | Coarser result / baseline | Finer result / baseline |
| --- | ---: | ---: |
| Daughter shells: 100 / 240 | 0.03108 | 0.91638 |
| Mother points: 140 / 300 | 1.04013 | 1.01149 |
| Decay angles: 72 / 192 | 0.66808 | 0.68463 |

With 100 daughter shells the amount below q=0.1 is about 19.5% of generated number instead of the baseline 97.5%, even though the original raw event momenta and initial geometric infrared production weight are identical. The daughter discretization can explain a large change without changing quadrature support. The angle response is substantial and nonmonotone across this three-point comparison; increasing the count alone is not a demonstrated convergence cure. Local mother-point changes are smaller in these particular probes. These are one-axis numerical sensitivities, not unique error attribution or a physical yield. No seed, interaction or tolerance was changed.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_partial_burst_axis_receipt.py \
      "results/fixed-bath-partial-burst-axis-$d" \
      "results/fixed-bath-partial-burst-traces-$d/grid2-seed3.json.gz" --packed |
      cmp - "results/one-to-two-partial-burst-axis-probe-$d.json"
    python -W error one_to_two_partial_burst_axis_probe.py daughter_coarse
    python -W error -m unittest test_one_to_two_partial_burst_axis_probe
