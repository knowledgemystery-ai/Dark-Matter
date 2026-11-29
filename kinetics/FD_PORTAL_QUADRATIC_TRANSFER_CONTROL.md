# Compare the quadratic propagators with the exact finite evolution

For the timelike rate relative to its zero-transfer value use
1+a s+(a²-b)s², where a=2M²/D0, b=1/D0 and
D0=M^4+(MΓ)^2. For elastic scattering use 1+2t/M²+3(t/M²)².
Keep the held state, original event geometry and all collision
quadratures. This tests the approximation in the low-transfer
reference only, rather than recommending it at arbitrary energy.

With the quadratic terms in both processes, the original live
warm difference relative to the exact reference is -7.75906e-8
at 512 and -7.75906e-8 at 1024 radial intervals. This is about
0.0264% of the magnitude of the earlier nonlinear feedback,
versus 4.87% with a linear transfer approximation. It does not
set a physical uncertainty, claim Fermi factors are negligible,
or include an evolving scalar.

Both actual 9.8 MeV snapshots are retained, and their native
energy checks, independent coefficient formula and thermal
reciprocity are verified.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_quadratic_transfer test_fd_portal_quadratic_profiles
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
  --export-profile --quadratic-transfer-mode both
~~~
[Matched exact and test profiles](results/fd-portal-quadratic-transfer-2026-11-29.json).
