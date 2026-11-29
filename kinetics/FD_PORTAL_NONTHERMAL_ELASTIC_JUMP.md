# Test small-jump approximations against the exact elastic warm moment

Use the same late frozen charged-lepton vacuum trajectory and exact
directed elastic quadrature. For each event compare the signed
observable difference with its input-centered first- and second-order
Taylor values. This is a diagnostic of a local drift–diffusion
generator on the given reference, not a separately evolved model.

As a fraction of the net exact elastic signal, truncating in q at
second order overestimates the endpoint kinetic increment by 20.04%
and underestimates the warm kinetic increment by 73.50%. Keeping only
drift even gives the wrong warm sign. The second-order warm error is
also 62.05% of the exact directed absolute activity, so cancellation
alone does not explain the discrepancy. Taylor in log q still
underestimates warm by 35.54%. Taylor in endpoint kinetic energy
reproduces that exact linear observable by construction, but its
warm error is 74.83%. Matching one moment is not a validation of
the full generator.

Events with |q_out−q_in| / max(q_in,1) > 0.25 contribute 94.11% of
the absolute warm activity. A hybrid using the q second-order
approximation only when both directions meet a 0.10 relative
cut has warm signed error -2.28e-5 of the exact net signal, but only
1.14% of warm activity is treated by the approximation. This
shows a possible local diagnostic regime, not an efficient solver
or a statement about all possible fluid approximations.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_elastic_jump
python -W error kinetics/fd_portal_nonthermal_elastic_jump.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json --segments 32
~~~
[Exact events, hybrid errors and coordinate controls](results/fd-portal-nonthermal-elastic-jump-2026-11-29.json).
