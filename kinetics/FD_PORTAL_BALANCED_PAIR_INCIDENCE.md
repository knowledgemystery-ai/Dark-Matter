# Preserve the pair chemical and thermal fixed point on the receiving mesh

In the held timelike vacuum charged-lepton operator, the forward
and inverse visible weights for an exact pair at energies a and b
have ratio exp(-(a+b)/T). Positive deposition of those two weights
separately need not preserve the same relation at the pivot energies.
The repair parallels the [elastic balance construction](FD_PORTAL_BALANCED_ELASTIC_INCIDENCE.md),
but the directions here use the **sum** of the two dark energies.

Take the geometric mean of the two positive original event weights
as a common symmetric pair mobility. Deposit that mobility by the
same two-daughter positive rule, then use the actual pivot energies
to reconstruct the two reciprocal Boltzmann factors. At common T,
the net source now vanishes at zero dark chemical potential for
every pivot and every admitted pair. At a common nonzero eta, the
forward-versus-inverse count contrast divided by their sum is
exactly -tanh(eta), so the pair reaction restores chemical
equilibrium rather than conserving arbitrary dark number.
This differs from elastic scattering, where arbitrary chemical
potential is admissible at the common temperature.

At the 512-interval resolution across the held states and event
rules, ordinary projection leaves a count-source L1 defect around
0.024%–0.036% relative to gross count. The restored equilibrium
closes below 2e-16 with the same normalization. The same small,
bounded log-odds tilt gives negative discrete entropy under the
unbalanced scheme and positive entropy after restoration.
The tilt is an adverse numerical witness, not an initial model.

For the off-equilibrium freely redshifted state, equilibrium
restoration does not uniformly improve individual gross moments.
It typically shrinks the warm q>32 error and the inverse total
error at the finer mesh, but it *increases* the error in gross
total forward number. At 512 intervals in the finer event rule,
that forward-number error changes from roughly 2e-6 to
4.0e-5–5.6e-5 relative. This is a trade-off for the tested
fixed states, not proof that the alternative makes a finite
inhomogeneous evolution or bath closure more accurate.

Reproduce with the pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_balanced_pair_incidence
python -W error kinetics/fd_portal_balanced_pair_incidence.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --fine
~~~
[Held balance and bias receipt](results/fd-portal-balanced-pair-incidence-2026-11-29.json).
