# Match both initial donor moments without undoing the cold seed

Start with the .95 Fermi chart already matched to the .99 initial donor number. Its initial energy is lower. Transfer a small amount of number from a lower warm donor band to a higher one, with smooth finite-support bumps and the transfer solved from the exact cell-energy deficit. Use two choices of bands, preserve number and restore energy to rounding, and enforce Pauli bounds. All initial q/T<.003 event rates are bitwise unchanged by either transfer. The resulting seeds are **nonthermal** and have the same number, the same energy, and the same initial cold events, but different warm occupations.

| Redistribution | Held late bulk N | Closed late bulk N | Held / closed late cold N |
| --- | ---: | ---: | ---: |
| Wide | .000485796 | .000488480 | 6.038×10⁻⁹ / 8.950×10⁻⁹ |
| Alternate | .000269776 | .000269325 | 3.437×10⁻⁹ / 3.592×10⁻⁹ |

The two moment-matched seeds give late bulk yields that differ by about 80%, even though they start with the same global constraints and cold events. On the wide seed, the late direct rate is dominated by positive induced contributions in .003≤q/T<.1; the cold induced term remains a loss, while the alternate seed has net induced loss in all three recorded bands. Restoring the seed energy in these two ways does not restore the large cold gain of the unconstrained .95 zero-chemical-potential seed. The closed cold counts here remain at most a fifth of that comparison. This shows that the constrained initial moments alone do not determine the finite spectrum; it is not a unique reconstruction or a statement about the physical donor.

Run `python -W error kinetics/one_to_two_both_massive_moment_matched_seed.py wide closed 16000 scratch-checkpoints`. The corresponding receipt reducer in the same directory verifies both exact packets, eight terminal trajectories and the separate cold/mid/warm rate decomposition.
