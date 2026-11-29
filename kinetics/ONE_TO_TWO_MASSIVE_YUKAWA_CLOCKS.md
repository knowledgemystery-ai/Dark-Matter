# Fixed-coupling Yukawa clocks in the held-parent experiment

This uses the same unpolarized Dirac parent N, massive daughter χ, and one massless spin-0 state for either the pure scalar vertex g or pure pseudoscalar vertex igγ₅. The on-shell spin trace, averaged over the parent spin, is 2g²(P·p±Mm)=g²(M±m)². The daughter is distinct, so no identical-final-state factor appears. [Particle Data Group two-body phase space](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf), Eq. 49.18, then gives Γ(r)/Γ(0)=(1−r²)(1±r)² at fixed M and the respective fixed coupling. Numerical four-component gamma-matrix traces in three rest-frame directions check both signs. The same scalar multiple applies to the entire modeled gain/loss kernel; no other channels, replenishment, or expansion are added. Neither toy vertex is asserted to be the project interaction.

| r | Pure coupling | Γ/Γ(0) | N relative to massless, tΓ(0)=.01 | N relative to massless, tΓ(0)=.02 |
| --- | --- | ---: | ---: | ---: |
| .5 | Scalar | 1.6875 | 71.54 | 1.406 |
| .5 | Pseudoscalar | .1875 | .1880 | .007384 |
| .9 | Scalar | .6859 | 75.91 | 1.444 |
| .9 | Pseudoscalar | .0019 | .002084 | .00007936 |

The original count enhancement at matched prescribed tΓ(r) is not universal at shared tΓ(0). The pure .9 pseudoscalar model samples tΓ(r)=.000019/.000038, not the already-evolved .01/.02 pair. The cold q/T<.003 component grows between those two early times; for the .9 scalar model the same absolute cold count falls from .00940692 to .00935112 while total N rises. This is a matched clock comparison on one held bath, not a physical yield, abundance, late-time claim or proof of spatial convergence.

Reproduce from the repository root using `python -W error kinetics/one_to_two_massive_yukawa_clocks.py kinetics/results 50` and `90`. All four original .02 states must be reproduced bitwise before accepting the respective full replays. For off-grid clocks we take one SSP step from an unchanged copy of the preceding full-step state; no linear interpolation is used. The .5 scalar .03375 clock extends the original trajectory without changing its step size. The .9 pseudoscalar 8000/16000 clocks drifted 1.062% in cold count; retained in the receipt, they are **not** the quoted pair. Additional short prefixes at 32000/64000-equivalent steps reduce the worst relevant drift to .0832%; they do not replay the full .02 endpoint. The remaining clocks use the original 8000/16000 refinements.
