# Attach the lower pinned EOS knots without resetting the old pressure anchor

The original EOS used in the held calculation starts at 9.25767 MeV
even though the exact supplied normalized table has lower knots.
Do not just lower the original pressure-integration anchor; that
changes the covered high-temperature pressure and energy density.

Keep the old high-temperature EOS exactly. Below the join, construct
a cubic Hermite entropy density through the exact lower entries and
match s and ds/dT to the old EOS at the join. Integrate the pressure
downward from the old P, recover rho=Ts−P and cv=T ds/dT, and do not
extrapolate below 8.39698 MeV. The inversion limits its bracket to
the tabulated range without clipping the actual recovered solution.
Use the original chart solver and inversion bracket where they were
originally safe. The 10.7 MeV checkpoint repeats exactly.

At the common 10.7 MeV readout, extending the same trajectory to the
8.5 MeV chart point adds about 0.4352% to the earlier frozen warm
increment and 0.6508% to the earlier warm suppression. The cumulative
warm ratio is about -2.94685e-4. These are accumulated collision
increments at a shared readout, not the change in kinetic energy
from cosmic expansion alone. The sampled 20/40 appended-panel
closures remain small relative to transferred heat.

The attached interval uses a particular monotone entropy interpolation
of the supplied table. It is not a model of neutrino decoupling,
an active scalar calculation, or a justification for continuing
below the last pinned knot.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_extended_eos
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --extend-eos \
  --stop-temperature .0085 --extra-panels 20
~~~
[Matched low-temperature evidence](results/fd-portal-nonthermal-low-eos-2026-11-29.json).
