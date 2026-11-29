# Measure supplemental collision panels without moving the original nodes

On the frozen late chart with the same retained q<=64 shells, evaluate
a separate timelike boost panel from 75 to 90 in squared boost coordinate.
Keep invariant-mass and angle nodes unchanged. For elastic scattering
keep the exact original mass/boost quadrature rectangle and compute
the three disjoint strips/corner that extend both caps from 42 to 52.
The original elastic measures reproduce byte-for-byte in the unit test.

With 32 time panels the added pair panel contributes 4.07e-31 of the
original signed warm kinetic increment. The added elastic strips and
corner contribute a combined 1.19e-13 of original signed elastic warm,
or 1.10e-13 of its directed absolute warm activity. The supplemental
signed elastic heat is 3.82e-16 of original signed elastic heat. Tiny
contributions are measured as separate integrals rather than the
difference between two almost equal full runs. Signed sums and
gross/absolute activity are both recorded. With 16 panels the ratios
differ by less than 0.3% of the tiny added contributions.

This tests only the named finite supplemental panels on the **frozen**
trajectory. It does not bound all momentum beyond them, all invariant
masses, or the perturbation of the fully coupled solution. It does not
alter the original collision kernels or the scalar assumption.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_cap_panels
for kind in pair elastic; do
  python -W error kinetics/fd_portal_nonthermal_cap_audit.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --mode "$kind" --segments 32
done
~~~
[Supplemental-panel and original integrals](results/fd-portal-nonthermal-extra-collision-panels-2026-11-29.json).
