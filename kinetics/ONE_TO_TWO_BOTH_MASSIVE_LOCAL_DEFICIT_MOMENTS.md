# Apply a localized donor deficit with both initial moments held fixed

Start from the exact ξ=.99 zero-chemical-potential fermion seed and preserve its total number and energy. Below donor E/T=.4, use the same occupation as the uniform-deficit .0028 or .004 comparison; smoothly return to the reference by .55. Two higher-energy compact packets compensate both lost moments. The cold collision events below q/T=.003 have exactly the same initial signed rates as in the corresponding uniform deficit, while global number and energy equal the no-deficit reference to rounding. The intervention is a constructed nonthermal seed, not a thermal chemical potential at all energies.

| Local deficit | Held/closed late bulk change vs original seed | Held/closed late cold number change | Closed late direct cold rate |
| --- | ---: | ---: | ---: |
| .0028 | +.1068% / +.0935% | +16.61% / +13.61% | +2.236×10⁻⁸ |
| .004 | +.1544% / +.1348% | +24.97% / +20.33% | +4.759×10⁻⁸ |

The unmodified closed seed has a negative direct cold rate at .02 (−1.58×10⁻⁸). Both localized comparisons flip this sign without changing the two initial global moments. This does not turn the finite cold induced term positive: the spontaneous component still keeps the net rate above zero. The matched late cold numbers stay within .5% of their respective uniform-deficit results on this chart, while their bulk changes are smaller. This particular perturbation is evidence that the narrow cold response depends on the resolved donor shape, not only on its total abundance or energy; the warmer compensation is explicit and is part of the constructed comparison.

Run `python -W error kinetics/one_to_two_both_massive_local_deficit_moments.py supercritical closed 16000 scratch-checkpoints`; reproduce the retained comparisons with `python -W error kinetics/one_to_two_both_massive_local_deficit_receipt.py kinetics/results/both-massive-local-deficit-moments-2026-11-29 kinetics/results`. No physical seed or cosmological abundance is inferred.
