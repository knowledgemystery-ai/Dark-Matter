# Massive r=.9: closed-parent and receiving-chart cross

Use the regenerated G240 order-two massive event chart, preserve the same 216-shell mother configuration as the earlier G180 closed experiment, and close both fermion counts and total energy. A common-temperature fugacity test and equality to the held rates at the initial thermal parent both hold to roundoff. Run the same SSP scheme at two uniform time resolutions, with independently verified inputs and atomic exact-state checkpoints.

| Receiver, at tΓ=.02 | Parent held | Parent closed | Closed/held |
| --- | ---: | ---: | ---: |
| G180, 16000 steps | .0095556395 | .0047945532 | .501751 |
| G240, 16000 steps | .0101052878 | .0050859186 | .503293 |

The G240 closure ratio is 1.003073 times G180's, although changing chart shifts the absolute closed count by 6.08%. Thus the roughly halved yield is not lost in this two-chart diagnostic. The absolute G240 population below q/T=.003 decreases by 1.45% from .01 to .02, while total scalar count grows. At the latter clock the direct event-cut derivative is −.0061260 and the total +.0049936. Both time levels and both cut projections distinguish the signs. Time refinement shifts late closed N by 9.57×10⁻⁶ relative. Entropy increases across the recorded times and the tested production clocks need no capacity limiter. This is an isolated bath test and not evidence for an actual cosmological production history, a physical width or complete spatial convergence. In particular, the 216-shell parent chart has not been varied in this cross.

To reproduce, run `python -W error kinetics/one_to_two_massive_donor_live_grid240.py 16000 scratch-checkpoints` (and 8000 separately). The immutable restart identity includes both the numerical chart and source file hashes. Validate the archived outputs with `python -W error kinetics/one_to_two_massive_donor_live_grid240_receipt.py kinetics/results`.
