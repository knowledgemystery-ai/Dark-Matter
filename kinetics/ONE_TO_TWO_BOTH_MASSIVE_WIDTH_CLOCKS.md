# Compare at the same external age with finite scalar kinematics

The earlier .05 scalar runs used an equal prescribed rest width. Now compare each finite scalar trajectory against its massless-scalar counterpart at the same external age, keeping fermion m/M=.9 and the respective illustrative pure scalar or pseudoscalar Yukawa coupling fixed. For u=μ/M and r=m/M, the width ratio to u=0 in the same channel is
`sqrt([ (1−r)²−u² ][ (1+r)²−u² ])/[(1−r)(1+r)] × [ (1±r)²−u² ]/(1±r)²`.
The first factor is two-body momentum and the second is the spin trace ratio. This is a model comparison with one collision clock and, where applicable, a dynamically closed mother. It is not an externally refill-clock case, where the reparametrization would change a second independent timescale.

| Model for the .05 scalar | Width ratio to zero scalar mass | tΓ(.05) at reference tΓ(0)=.02 | Held N versus zero scalar | Closed N versus zero scalar |
| --- | ---: | ---: | ---: | ---: |
| Pure scalar | .865126 | .0173025 | .02227 | .04414 |
| Pure pseudoscalar | .649294 | .0129859 | .01693 | .03358 |

Both late reference times now sample the finite-scalar chart **before** the late closed cold-rate reversal seen around .0196 in its own clock. All four matched cuts have a positive cold rate at the reported reference times, while the .05 bulk yield remains strongly suppressed relative to the matching massless scalar case. This does not mean the same physical cold sign has changed again at fixed tΓ(.05); the snapshots moved when the rest width changed.

Start from SHA-pinned .005 checkpoints and take fractional SSP steps from copies of the last preceding exact state. The continued uniform branches must reproduce all four original .02 endpoints bit for bit; no interpolation of the observables is used. Compare both original timesteps. To reproduce one orbit, run `python -W error kinetics/one_to_two_both_massive_width_clock.py closed 16000 kinetics/results kinetics/results/both-massive-width-start-2026-11-29 kinetics/results/both-massive-closed-2026-11-29`. This is not a physical estimate of the absolute width or any cosmological abundance.
