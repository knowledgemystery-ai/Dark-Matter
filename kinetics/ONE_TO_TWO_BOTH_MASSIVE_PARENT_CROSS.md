# Swap only the mother occupation at two retained daughter states

At tΓ=.02, freeze the exact held or the exact closed G240 daughter state and evaluate the same signed q/E events with each of two mother occupations: the original thermal state or the actual late closed state. This is an instantaneous diagnostic, not a simulated reset or four finite trajectories. For effective event occupations A, D, B, the change caused by swapping A at fixed daughters is exactly ΔA(1−D+B) times the positive event weight. Check this identity at each event and recover the two diagonal observations.

| Scalar mass ratio | Daughter state | Cold rate with thermal mother | Cold rate with actual closed mother |
| --- | --- | ---: | ---: |
| .001 | Held | −.00605249 | −694.6771 |
| .001 | Closed | +341.1695 | −.00623160 |
| .05 | Held | +3.55839×10⁻⁷ | −1.04053×10⁻⁶ |
| .05 | Closed | +1.09385×10⁻⁶ | −1.58379×10⁻⁸ |

For the .05 scalar, changing the mother alone at each frozen daughter state flips the late cold sign, and attending to the changed daughter history reduces the magnitude of the mother intervention in the actual closed pair. For the .001 scalar the two diagonal cold rates are both negative and small in comparison with the two crossed rates. The near-diagonal cancellation cannot be understood by saying that the mother was almost thermal or by perturbing only a total integrated number. The large crossed values are rates for deliberately mismatched occupations, not predictions of persisting rates or physically realizable reset histories.

Reproduce the byte-pinned endpoint diagnostic with `python -W error kinetics/one_to_two_both_massive_parent_cross.py kinetics/results`. The same fixed prescribed width and laboratory q/T=.003 cut are used throughout. No thermalization or cosmological production claim follows.
