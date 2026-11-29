# Finite scalar mass in the massive-fermion held bath

Evolve the separately admitted G240 q/E chart with a fixed thermal parent, m_fermion/M=.9, and the **same prescribed rest width** for each scalar mass. Receiving-shell volumes still use momentum; the two scalar/fermion energies use their own massive shell means. Use two uniform time resolutions at tΓ=.01 and .02. These are fixed-geometry dimensionless laboratory clocks, not equal elapsed times for any specified physical matrix element.

| Scalar μ/M | Total at tΓ=.02 | Relative to zero scalar mass | Absolute cold q/T<.003 behavior over the interval |
| --- | ---: | ---: | --- |
| .001 | .010100 | .9994 | Decreases by about .72%; late direct cold rate is negative. |
| .05 | .00025803 | .02553 | Increases from 2.57×10⁻⁸ to 3.50×10⁻⁸; late direct cold rate is positive. |

The .05 test has about 39 times fewer scalars than its massless-scalar control at .02, even though the small cold subset is still accumulating. The different endpoint sign does not mean more cold production: the absolute cold population is about five orders of magnitude smaller. Both choices have no active capacity limit on their tested trajectories, and the terminal count and energy ledgers are independently checked. None of these results establishes convergence between receiving charts or a physically allowed abundance.

Reproduce with `python -W error kinetics/one_to_two_both_massive_conservative.py .05 16000 --checkpoints scratch-checkpoints` (or .001 and 8000). Validate the raw terminal states against the same-width massless-scalar control using `python -W error kinetics/one_to_two_both_massive_flow_receipt.py kinetics/results/both-massive-fixed-flow-2026-11-29 kinetics/results/one-to-two-massive-donor-adapted-grid-2026-11-29.json`.
