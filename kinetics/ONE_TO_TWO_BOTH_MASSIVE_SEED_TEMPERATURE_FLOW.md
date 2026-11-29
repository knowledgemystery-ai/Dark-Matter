# Evolve two colder seeds on the same heavy scalar events

Keep the G240 positive q/E event geometry, fermion mass .9M, scalar mass .05M, and prescribed rest width fixed. Change only the starting fermion temperature from ξ=.99 to .98 or .95. Compare a held mother and a dynamically closed 216-shell mother, each at two uniform timesteps. The initial continuum source check, exact event identity, positive capacities and (for the closed run) both counts and total energy remain independent gates.

| Initial ξ | Held late total change from .99 | Closed late total change from .99 | Held/closed absolute cold number change from .99 |
| --- | ---: | ---: | ---: |
| .98 | +1.888% | +1.854% | +12.93% / +11.51% |
| .95 | +8.749% | +8.549% | +71.84% / +62.45% |

The .98 seed admits some positive *events* at the start but no positive mode after integrating over parent energy by the analytic threshold. Its closed late cold derivative is positive (+7.98×10⁻⁸), unlike the .99 closed case. The .95 seed starts with a positive integrated mode and increases late production, but does not reproduce the much larger light-scalar cold count. Even for .95 the signed induced term **inside the cold cut** is negative at .02 in both bath treatments, despite small positive induced contributions to the *total* rate. The cold numbers in the .95 experiment are about 6.02×10⁻⁸ held and 4.52×10⁻⁸ closed. One cannot infer an evolved cold spectrum from the sign of the initial gain.

This is a conditional initial-state change, not a physical statement that the daughter bath actually has any chosen starting temperature. Reproduce one branch with `python -W error kinetics/one_to_two_both_massive_seed_temperature_flow.py .95 closed 16000 scratch-checkpoints`. Validate all eight archives with `python -W error kinetics/one_to_two_both_massive_seed_temperature_receipt.py kinetics/results/both-massive-seed-temperature-flow-2026-11-29 kinetics/results`.
