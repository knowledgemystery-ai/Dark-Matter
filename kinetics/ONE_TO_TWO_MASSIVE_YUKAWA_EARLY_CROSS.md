# Early count reversal at a shared external clock

The independent continuum gain calculation shows that the r=.9 pure scalar Yukawa example has a large local initial Bose gain yet a **smaller** integrated initial source at equal external tΓ(0). The evolved clock pair shows **larger** r=.9 accumulated number by tΓ(0)=.01. To verify this reversal in the same family, integrate both masses from zero scalar occupation, for two q/E receiving charts (G180 and G240) and two timesteps on each. The massless chart keeps its established seed; the massive seed keeps the same fermion temperature and distinct massive energies. Only the massive evolution advances by an additional factor .6859 in each time step. The initial r=.9 count slopes are .8013 of massless on both charts, consistent with the independent continuum integral. This is one pure scalar toy coupling, not the pseudoscalar or physical-model result.

| Receiving chart | Last stored below massless | First stored above massless | Finest neighboring count ratios |
| --- | ---: | ---: | ---: |
| G180 | .000110 | .000115 | .956, 1.026 |
| G240 | .000105 | .000110 | .963, 1.042 |

Time refinement preserves the bracket on each chart, but changing the receiver shifts it by one sampled interval. These are adjacent **sampled** times of crossing in a static bath, not a unique continuum crossing, physical onset or cosmological time. The production count is conserved against the fermion increment and rate-weighted energy is integrated independently. Four raw sample sequences include every sampled clock, not just the two near the sign change. No late nonthermal spectrum is inferred here.

Run `python -W error kinetics/one_to_two_massive_yukawa_early_cross.py 240 1600` (and chart 180 or 800 steps) to reproduce one sequence. Validate all archived samples with `python -W error kinetics/one_to_two_massive_yukawa_early_receipt.py kinetics/results`.
