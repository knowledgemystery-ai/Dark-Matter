# Close the parent on the same dual-mass event chart

Hold the .9 fermion mass ratio, both scalar choices, G240 daughter energy means, all q/E events and common prescribed width fixed. Replace the thermal held mother by a dynamically closed 216-shell mother. With both daughters massive, the energy ledger uses the scalar's **massive** energy mean as well as the fermion's. Event detailed balance with nonzero chemical potentials and initial reduction to the held rates are verified before evolution. Two independent time grids retain positivity, both closed number invariants, total energy and increasing sampled entropy.

| Scalar μ/M | Held late N | Closed late N | Closed/held late cold number | Closed late direct cold rate |
| --- | ---: | ---: | ---: | ---: |
| .001 | .010099607 | .005082436 | .49115 | −.00623160 |
| .05 | .0002580331 | .0002572680 | .79383 | −1.58379×10⁻⁸ |

Closure cuts the late .001 bulk yield nearly in half. The .05 bulk change is just −.2965%, but the cold q/T<.003 number is 20.62% below its held value. At .02 its direct cold rate is negative on the closed chart and positive (+3.55839×10⁻⁷) on the held chart. The closed .05 projected cold *count* nevertheless rose from 2.34242×10⁻⁸ at .01 to 2.78050×10⁻⁸ at .02: a finite-window increment is not an endpoint derivative. This small late derivative is a numerical observation to be tested across receiving grids, not a matter of assumed convergence. No physical abundance follows from these prescribed static-bath clocks.

Run `python -W error kinetics/one_to_two_both_massive_closed.py .05 16000 scratch-checkpoints` for one trajectory and `python -W error kinetics/one_to_two_both_massive_closed_receipt.py kinetics/results/both-massive-closed-2026-11-29 kinetics/results/one-to-two-both-massive-fixed-flow-2026-11-29.json` to reconstruct the pinned comparisons.
