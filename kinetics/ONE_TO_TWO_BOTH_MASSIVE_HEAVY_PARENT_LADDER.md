# Check the near-zero late heavy-scalar rate against parent mesh resolution

Fix the m_D/M=.9, μ/M=.05 G240 daughter chart, the exact positive event geometry and ξ=.99. Vary only the mother receiver size across 144, 216 and 300 shells, using actual massive daughter energy means and both closed count invariants. The parent remains closed; no replenishment, cosmology or receiving change is introduced.

| Mother shells | Late scalar N at .02 | Direct cold rate at .015 | Direct cold rate at .02 |
| --- | ---: | ---: | ---: |
| 144 | .000257266722 | +3.57012×10⁻⁷ | −1.63434×10⁻⁸ |
| 216 | .000257268022 | +3.57859×10⁻⁷ | −1.58379×10⁻⁸ |
| 300 | .000257268366 | +3.57958×10⁻⁷ | −1.57918×10⁻⁸ |

The 144 and 300 receiver alternatives change the late total by at most 5.1×10⁻⁶ relative, compared with the 216 case. The corresponding direct cold rates change by +3.19% and −0.29% in magnitude, both still negative. Both projected and direct definitions have positive interior and negative endpoint signs under both tested time refinements. The later negative rate is not due to one single 216-shell choice. This check does not establish convergence or extend to the different starting temperatures.

Run `python -W error kinetics/one_to_two_both_massive_heavy_parent_ladder.py 300 16000 scratch-checkpoints` and validate the eight archived terminal/interior states via `python -W error kinetics/one_to_two_both_massive_heavy_parent_ladder_receipt.py kinetics/results/both-massive-heavy-parent-ladder-2026-11-29 kinetics/results`.
