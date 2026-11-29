# Three conserved moments fix a closed numerical Gibbs reference

The [closed-parent admission](ONE_TO_TWO_Q_FIRST_LIVE_PARENT_STATIC.md) preserves (N_A+N_\phi), (N_A+N_\chi), and total energy. This control solves for their constrained Gibbs state on exactly the active finite q/E nodes, keeping inactive cells at their initial values. Now neither the temperature nor the parent chemical potential is prescribed.

For dimensionless inverse temperature β relative to the initial T, scalar Bose offset η>0 and daughter FD offset δ, the equilibrium arguments are `βq+η` for the scalar, `δ−βq` for the daughter Fermi logistic, and `δ−η−βE_A` for the massive parent logistic. The relations between the three offsets and common temperature enforce detailed balance by the conservative interpolation identities. Strict entropy concavity on the active occupation capacities makes this interior Gibbs state the unique maximum subject to **those** three linear invariants. This is not a proof of uniqueness of all stationary states of the collision operator, or of convergence/accessibility if other invariants or boundary states matter.

| Parent shells (G180 daughters) | T_final / T_initial | µ_φ / T_final | µ_χ / T_final | µ_A / T_final | Stationary scalar N / T_initial³ |
|---:|---:|---:|---:|---:|---:|
| 144 | .9145759 | −.3504660 | .4449402 | .0944742 | .06068281 |
| 216 | .9145985 | −.3503395 | .4448924 | .0945529 | .06069608 |

Roots from three well-separated seeds agree to 1.2e−14, the invariant errors are below 3e−16 relative, and the signed rates balance within 6e−15 of gross. The stationary cold number below q=.003 is about 1.08e−9 on either finite chart using fractional shell weights. The closed bulk scalar number is smaller than the [distinct held-parent Gibbs value](ONE_TO_TWO_Q_FIRST_GIBBS_REFERENCE.md), about .09176 on G180. This is a reservoir distinction in a numerical fixture, not a physical endpoint or a conclusion about the transient .02 trajectory.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error one_to_two_q_first_closed_gibbs.py |
      cmp - results/one-to-two-q-first-closed-gibbs-2026-11-29.json
    python -W error -m unittest test_one_to_two_q_first_closed_gibbs
