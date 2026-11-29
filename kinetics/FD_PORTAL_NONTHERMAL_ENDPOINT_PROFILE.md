# Export the actual late fermion profile and check moment reconstruction

For the same late charged-lepton vacuum calculation, export both the
frozen and finite projected shell histories at the final scale factor.
The arrays are retained comoving pivots q = p_com/D0, control volumes,
free nodal occupations, and signed projected cell-number increments.
They do not include an evolved scalar, an extrapolation of unknown
collision increments past q=64, or a primordial CLASS input.

Compare the original-element event observable to three direct
reconstructions of its incremental endpoint moment: control-volume
mass evaluated at the pivot, continuous occupation-increment linear
interpolation on q, and constant occupation increment inside each
control volume. The last of these maintains the exact integrated
number increment but need not maintain nonlinear moments. The
linear interpolant is the quadrature reconstruction used to evaluate
local Pauli factors; it is not the exact control-volume measure.

The distinction is expected. Projecting a collisional increment
conserves local physical energy, not every redshifted moment. With
redshift ratio r<1, the later kinetic weight of a local event energy E
is sqrt(m² + r²(E²−m²))−m, which is convex for a massive fermion.
Linear interpolation in local energy need not preserve even this
basic moment, and the warm selector supplies additional curvature.

Compare absolute reconstruction differences and then subtract
the independently reconstructed frozen increment from each finite
increment. The small feedback coefficient need not inherit the
full absolute bias if the frozen and finite errors are correlated.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error kinetics/fd_portal_finite_nonthermal_bath.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --n 512 --segments 32 --fine --rate-one --stop-temperature .0098 --extra-panels 12 \
  --export-profile > /tmp/endpoint-profile.json
python -W error kinetics/fd_portal_nonthermal_endpoint_audit.py /tmp/endpoint-profile.json
~~~

At 512 intervals, the absolute warm increment from the continuous
linear reconstruction is 5.62e-4 above the original-event result
(0.0562% of that increment). This representation error is larger
than the physical finite correction, about 2.94e-4 of the increment.
At 1024 intervals with the same angular/time quadrature, the absolute
continuous difference drops to 1.41e-4; the pivot-only difference
drops from 1.565e-4 to 3.914e-5, almost a factor of four. The 256-run
also changes angular and time quadrature, so it is not the isolated
radial contrast.

In the matched finite-minus-frozen difference, the continuous
reconstruction error is much smaller: 0.0538% of the event-based
correction at 512, falling to 0.0134% at 1024. Cancellation here does
not certify the absolute exported profile. The projected and separately
integrated constant-cell number increments match the original event
control in these cases. The exported profiles are positive per source
checks and are valid only for the specified retained late fermion model.

[Audit ledger](results/fd-portal-nonthermal-endpoint-audit-2026-11-29.json)
and archived [512-interval profile](results/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz)
(with 513 pivots, including endpoints).
