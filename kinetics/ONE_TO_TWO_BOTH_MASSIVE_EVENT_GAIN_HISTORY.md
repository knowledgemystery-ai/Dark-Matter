# Resolve the signed finite-time rate into its event terms

At each archived state, evaluate the same held-parent collision events with their actual interpolated occupations A, D, and B (parent, daughter fermion, scalar). Algebraically the signed rate per positive event weight is A(1−D) + (A−D)B. The first term is spontaneous forward injection; the second is the difference between forward stimulation and the inverse event. We check their sum against every archived event and retain both full and q/T<.003 cuts. This freezes the states for diagnosis; it is not a separate evolution with stimulation disabled.

For the .001 scalar, 3.80% of the event geometry weight allows positive gain at the initial seed. At .02 only .00406% of that geometry weight still has a positive coefficient. In the cold cut the spontaneous late rate +.00011688 is more than offset by a net induced term −.00616937. This accounts for a negative cold rate even though the total number is growing.

For the .05 scalar, none of the admitted events has a positive gain coefficient at the initial, .01 or .02 snapshots. Its late cold spontaneous injection +3.26005×10⁻⁶ exceeds the net induced loss −2.90421×10⁻⁶, producing a small **positive** cold number rate without positive linear Bose gain at that state. Across all q that induced term cancels about 11.35% of the late spontaneous rate. The sampled daughter occupancy nowhere falls below its seed in either case on G240; this is a measurement at three snapshots, not a pointwise guarantee at all times.

Reproduce with `python -W error kinetics/one_to_two_both_massive_event_gain_history.py kinetics/results`. This exact decomposition applies only to independent held-parent vacuum runs under a prescribed width and is not a mechanism claim for a physical cosmology.
