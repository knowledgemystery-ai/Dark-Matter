# Estimate the omitted visible-temperature and expansion response

This is a perturbative control on the prescribed late vacuum
pair-plus-elastic chart, not an evolving two-bath solution.
The freely redshifted fermion occupation and unperturbed scalar
background are retained in the reference kernels. A first-order
fermion injection is deposited on coordinates linear in the local
event energy, so the dark deposited energy and the independently
summed local transfer agree at the anchors.

Use one interpolated fermion source to drive both sectors. At a
fixed log scale factor x, define the dark comoving energy shift
as the sum of the redshifted energies of the accumulated
fermion increments. The same local dark heat rate Q per unit x
produces visible comoving entropy derivative -Q/T. The induced
visible comoving energy is T times the entropy shift. The
temperature response follows from the EOS heat capacity, and
the expansion response is half the fractional perturbation of
the combined background energy density. Redshift pressure work is
separately integrated so the equal-and-opposite heat transfer
does not require the *accumulated* comoving energies to cancel.

Finally differentiate the original-event pair and elastic moments
with respect to visible T on this chart, holding the dark reference
occupation fixed. Use two centered derivative widths. The rate
gets a separate factor from the perturbed H in the time conversion.
This yields the leading correction from the omitted visible and
expansion response, not an evolution of those backgrounds with the
finite Pauli terms. It does not include reheating or redistribution
of the scalar spectator.

At 512 radial intervals and 32 time panels, the endpoint visible
temperature is lower by 1.256e-5 relative to the prescribed chart;
the Hubble shift there is +4.31e-7. The induced kinetic correction
in the smooth q>32 window is -9.24e-5 of the combined linear
pair-and-elastic increment. In that normalization the temperature
part is -9.26e-5 and the Hubble time-conversion part is +2.44e-7.
The dominant change comes from the cooler visible occupation, not
from a comparably large change in the expansion rate. Its magnitude
is about 46% of the independently computed fixed-chart occupation
feedback, not a full nonlinear correction to the cosmological spectrum.

Dark and visible pressure-work ledgers close within 1.8e-6 relative
to cumulative transferred heat on the fine run. Exposure outside the
retained support is monitored separately. The centered visible
temperature derivatives have an independent option using analytic
derivatives of the visible FD occupation at fixed physical event
momenta. More complete feedback would also require a consistent
evolution of the dark reference and the scalar background.

The independent [fixed-chart occupation calculation](FD_PORTAL_TWO_BALANCE_PAIR_ELASTIC.md)
measures a different weak-feedback term and is used only as a scale
comparison. Neither control establishes a complete plasma history,
a relic spectrum, or a CLASS input.

Reproduce with pinned normalised EOS:
~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_late_bath_tangent
python -W error kinetics/fd_portal_late_bath_tangent.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --radial 512 --segments 32 --fine
~~~
[Signed response and conservative ledger data](results/fd-portal-late-bath-tangent-2026-11-29.json).
