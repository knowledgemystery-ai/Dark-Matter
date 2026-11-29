# Extend the late calculation on the original EOS to 9.80 MeV

Keep the exact original 32 panels through the 10.70 MeV reference
point and append 12 or 24 more. Recover the visible bath and update
the nonthermal state exactly as before. For the primary comparison
evaluate both the original and extended trajectories with the same
kinetic readout, redshifted to the original scale factor. Those are
historical source increments on a common reference, not claims about
kinetic energy physically measured at two different times.

At the original endpoint, both native frozen and live observables
repeat exactly. On the new interval, the added frozen warm increment
is 0.20975% of the previous one, while the additional warm suppression
is 0.31272% of the earlier suppression. The ratio of those two cumulative
increments changes from -2.94054e-4 to -2.94356e-4. The 12 and 24 appended
panel calculations resolve the same contrast. The energy closure
residual stays below 2.11e-5 relative to transferred heat.

As a separate check, evaluate the same extended trajectory at its own
later scale factor. This changes the frozen warm kinetic reading by
-10.10% from redshifting the momentum, not from dropping collision
events. The initial checkpoint and both physical heat/entropy histories
are unchanged by the choice of diagnostic. This continuation uses the
existing pressure anchor and a free scalar; it is not a final
abundance calculation or an extrapolation below the EOS support.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_nonthermal_continuation
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12
~~~
Use 24 for the second mesh, or add `--observe-at-stop` for the distinct
later-readout check. [Exact continuation ledgers](results/fd-portal-nonthermal-continuation-2026-11-29.json).
