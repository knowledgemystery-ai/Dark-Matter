# Closed massive G240: isolate the mother receiving grid

Keep the 45,316 massive r=.9 order-two collision events, the G240 daughter grids and the prescribed rest width untouched. Change only the closed mother mesh (144, 216, 300 shells), preserving the chemical detailed-balance check, matching the initial held rates, and recording both independently verified number ledgers and total energy. Use two uniform timesteps per alternative; the 216 reference is the already archived crossed calculation.

| Mother shells | Closed N/T³ at tΓ=.02 | Closed/held | Direct q/T<.003 rate |
| --- | ---: | ---: | ---: |
| 144 | .0050838148 | .503085 | −.00612336 |
| 216 | .0050859186 | .503293 | −.00612603 |
| 300 | .0050617194 | .500898 | −.00554998 |

Finest-time closed total changes by −.041% and −.476% relative to mother G216, so the comparison is nonmonotonic as the mother is refined. The relative time sensitivity of these integrated counts is below 2.6×10⁻⁵. Almost half the held yield remains on all tested mother charts, and in each case the absolute cold count decreases from .01 to .02 as total N increases. The magnitude of the late cold rate decreases by 9.4% on G300 relative to G216: the sign is more stable here than the magnitude. These are discrete controls for a single rest clock and a static closed parent, not a converged distribution or a physical production history.

Reproduce one alternative with `python -W error kinetics/one_to_two_massive_g240_parent_ladder.py 300 16000 scratch-checkpoints`. Reduce the archived exact terminal states with `python -W error kinetics/one_to_two_massive_g240_parent_ladder_receipt.py kinetics/results/massive-g240-parent-ladder-2026-11-29 kinetics/results`.
