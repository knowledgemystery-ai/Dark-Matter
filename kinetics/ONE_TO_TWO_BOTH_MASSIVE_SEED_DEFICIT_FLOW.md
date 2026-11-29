# Cross the analytic initial gain threshold at one fixed seed temperature

At ξ=.99 with the heavy scalar .05M and fermion .9M, introduce negative donor μ_D/T=−.0028 or −.004. This changes the Fermi seed but not the G240 event geometry, width, temperature, or parent initialization. The exact event threshold .002598 permits positive events in both cases. Only .004 exceeds the exact local initial gain threshold .003075. Compare both seeds in held and dynamically closed mothers at two time resolutions.

| Deficit −μ_D/T | Held late bulk change vs zero deficit | Closed late bulk change | Held/closed late absolute cold change |
| --- | ---: | ---: | ---: |
| .0028 | +.470% | +.449% | +16.80% / +13.99% |
| .004 | +.678% | +.647% | +25.26% / +20.89% |

Despite the two seeds straddling the initial integrated threshold, both have a negative cold induced term at .02, and no event in the measured cold cut retains positive gain at that endpoint. Their net cold rates remain positive due to the spontaneous source. For the closed mother the .02 direct cut changes from −1.58×10⁻⁸ at zero deficit to +4.05×10⁻⁸ or +7.52×10⁻⁸. Bulk differences remain below 1%, and cold number stays below 4.4×10⁻⁸ across these choices. Initial gain onset is not a switch that predicts the finite cold yield or final signed source.

The exact seed has independent q/E and parent-rest-angle witnesses for the spontaneous source, plus independently integrated energy (held) or conserved energy and paired sums (closed). Reproduce one branch with `python -W error kinetics/one_to_two_both_massive_seed_deficit_flow.py .004 closed 16000 scratch-checkpoints`. Reduce the archived orbits using `python -W error kinetics/one_to_two_both_massive_seed_deficit_receipt.py kinetics/results/both-massive-seed-deficit-flow-2026-11-29 kinetics/results`. These are imposed numerical inputs, not a physical chemical potential.
