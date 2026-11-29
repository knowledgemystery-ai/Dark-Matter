# Hold the initial donor number fixed while lowering its temperature

For scalar μ/M=.05 and fermion m/M=.9, the earlier ξ=.95 zero-chemical-potential seed was both colder and less populated than ξ=.99. Now fit a positive chemical potential to match the exact original discrete donor number on G240, with all q/E events, masses, width and parent initialization fixed. The fitted μ_D/T is .1295657251; seed numbers agree at .353967925316 to rounding. Initial donor energy is 3.49% lower, so this is a number control and not an energy control.

For q/T<.003, the largest allowed value of ((1−ξ)E-e-μ_D) is bounded above by −.1184. Thus every initial cold event has negative gain, independent of the receiving interpolation rule for this continuum Fermi state. The direct finite-grid check also finds no positive cold events. Spontaneous injection remains positive; gain and signed total injection are distinct.

| Parent treatment | ξ=.95 with original number, late scalar N | Relative to ξ=.95 with μ_D=0 | Late cold N relative to ξ=.95 with μ_D=0 |
| --- | ---: | ---: | ---: |
| Held | .00023537735 | .83881 | .05348 |
| Closed | .00023513927 | .84200 | .07083 |

The increase seen in the original zero-chemical-potential cooling run does not survive holding the initial number fixed. The matched late cold count is only about 3.2×10⁻⁹ in both bath treatments. These controls compare two imposed seed preparations; they do not independently isolate the donor energy change or identify the correct physical Fermi seed. No cosmological inference follows.

Run `python -W error kinetics/one_to_two_both_massive_number_matched_seed.py held 16000 scratch-checkpoints` (or `closed`) and use `python -W error kinetics/one_to_two_both_massive_number_matched_seed_receipt.py kinetics/results/both-massive-number-matched-seed-2026-11-29 kinetics/results` for the retained comparison.
