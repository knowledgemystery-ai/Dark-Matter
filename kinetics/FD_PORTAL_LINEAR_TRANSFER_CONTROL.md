# Restore the leading momentum dependence of the propagators

On the exact same late finite-state reference compare the first-order
Taylor term in s for pair production and t for elasticity. If
D0=M^4+(MΓ)^2, use (1+2M² s/D0)/D0 on the timelike side, and use
1+2t/M² times the spacelike kernel's zero-transfer factor. The
retained nodes, spin terms and Fermi factors are unchanged. The
code rejects nonpositive elastic Taylor factors rather than
silently clipping them. This is a tested approximation for the
held benchmark, not a high-energy formula.

At 512 radial intervals, first-order propagation in both channels
moves the original evolved warm endpoint by -1.43223e-5 relative
to the exact live value. By comparison, holding the propagator at
zero transfer gives -3.06645e-3. Restoring the leading terms reduces
the absolute discrepancy by about 214×, but the remaining discrepancy
is 4.87% of the magnitude of the isolated nonlinear warm feedback.
Pair and elastic leading-term discrepancies alone are -1.39669e-5
and -3.55323e-7 of the live signal, respectively. These are distinct
from the change in the finite-minus-frozen correction itself.

Match both channels on a separate 1024 radial grid and preserve the
individual energy/occupation controls and the cold additivity check.
No scalar, transfer-function or model-uncertainty assertion follows.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_linear_transfer
for mode in pair elastic both; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
    --export-profile --linear-transfer-mode "$mode"
done
~~~
[Archived signed comparisons and original-feedback denominators](results/fd-portal-linear-transfer-comparison-2026-11-29.json).
