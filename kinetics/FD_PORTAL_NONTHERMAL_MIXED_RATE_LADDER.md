# Measure the rate scaling of the finite pair–elastic interaction

Start from the same charged-lepton vacuum late history and preserve
512 radial intervals, 32 time panels, retained q<=64, and all original
collision quadratures. For each common computational multiplier r,
evolve the combined, pair-only and elastic-only controls independently.
For each control subtract r times its own linear increment, divide by
r², and take the combined value minus the sum of the separate controls.

The response is expressed relative to the absolute combined rate-one
finite correction, not to a per-channel tiny observable. Elastic-only
relative number is not reported; in the common absolute number ledger
it contributes only floating residuals. Use exact rate-one agreement
with the prior checkpoints to test the unchanged solver and record the
separate changes in number, endpoint kinetic energy, and warm kinetic
energy. This scans artificial collision rates, not the microscopic
coupling, and does not change the freely redshifting scalar.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_rate_ladder
for case in both pair elastic; do
  python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
    kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
    --n 512 --segments 32 --fine --channels "$case" --rates .25 .5 1 2 4
done
~~~
[Finite rate-ladder ledgers](results/fd-portal-nonthermal-mixed-rate-ladder-2026-11-29.json).

The five normalized mixed warm values span 0.145% of their rate-one
magnitude, without a sign change. This checks the near-quadratic scaling
over finite sampled rates rather than declaring an exact quadratic law.
At r=0.25 the mixed warm coefficient is -1.72380e-4 relative to the
combined warm linear increment.

An independently developed resolved tangent retains separate pair and
elastic first-order occupation/entropy histories. Each drives each
measured kernel through Pauli, visible temperature, and inverse H
responses. Integrate the two off-diagonal terms, without prescribing
their signs or using the finite contrasts as inputs. The resulting
mixed warm coefficient is -1.72443e-4, within 0.037% of the r=0.25
finite scaled difference. The pair-source → elastic-response direction
accounts for 95.16% of that signed mixed warm term. Summing the two
directions, the Pauli response accounts for 93.57% of it. The original moments are evaluated using one
common retained mask at the sampled times. See the full mechanism
tensor and both grids rather than extrapolating to an untested kernel.

~~~sh
python -W error kinetics/fd_portal_free_mixed_tangent.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --radial 512 --segments 32 --fine
~~~
[Independent mechanism tensor and pressure-work audit](results/fd-portal-nonthermal-mixed-tangent-2026-11-29.json).
