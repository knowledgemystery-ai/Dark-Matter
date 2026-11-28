# Local quadrature-axis diagnostic for the rejected native transfer bridge

This diagnostic does not change the original bridge gate or extrapolate
past either fixed momentum. From the complete rejected pair, select the
largest absolute contribution to the drift of gross inverse charged
energy on each side of its kinematic crossing. This chooses zero-based
panels 2 (before crossing) and 227 (after crossing), then freezes their
midpoints (q=0.0016676779943751536) and (q=0.003496616613543191).
Selection is based on absolute contributions, not on relative values
in panels carrying negligible mass.

At each fixed midpoint evaluate the original medium angular/radial
quadrature, an equivalent reflected-azimuth version at the same orders,
three one-axis refinements, and a combined refinement. The coarse
reference at the same fixed q is evaluated as a separate row. The outer
scalar (q) integration is held out by construction; the varied axes
are cosine order, charged radial-energy order, and azimuthal order.
The independent stock reflection control is required separately at each
point. Forward and inverse responses are individually normalized by
their own positive medium values; the net response is normalized by
the greater medium gross value to avoid division near cancellation.
The reported joint-minus-single-axis sum is local nonadditivity, not an
error estimate. These selected points can inform a targeted next
experiment but cannot identify a global failure cause, certify convergence,
or supply an integrated bridge rate.

## Observed outcome

| Fixed midpoint | Joint coarse-to-medium inverse difference (coarse minus medium) | Difference from coarse azimuth alone | Medium-to-fine inverse difference (fine minus medium) |
|---|---:|---:|---:|
| Before crossing, panel 2 | +2.9813584e−5 | +2.9813585e−5 | −3.440029e−8 |
| After crossing, panel 227 | +1.0786195e−3 | +1.0785833e−3 | −7.615126e−6 |

The coarse azimuth explains the fixed-point inverse differences to
absolute residuals of 7.8 × 10⁻¹³ and 3.62 × 10⁻⁸,
respectively, on the medium inverse normalization. With the medium rule
as base, cosine-only and radial-energy-only changes are below 3 × 10⁻¹⁵ in the inverse channel at both points. Reflection parity
agrees with the stock angular rule to 3.58 × 10⁻¹⁶. This
isolates the local azimuth sensitivity on two deliberately selected
probes, not the integrated discrepancy.

From `kinetics/` run:
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p /tmp/native-transfer-probes
for panel in 2 227; do
  for rule in 0 1 2 3 4 5 6; do
    python -W error finite_mass_qed_native_transfer_axis_probe.py results "$panel" "$rule" \
      > "/tmp/native-transfer-probes/axis-probe-$panel-$rule.json"
  done
  python -W error finite_mass_qed_native_transfer_coarse_azimuth.py results "$panel" \
    > "/tmp/native-transfer-probes/coarse-azimuth-$panel.json"
done
python -W error finite_mass_qed_native_transfer_axis_receipt.py results /tmp/native-transfer-probes
python -W error -m unittest test_finite_mass_qed_native_transfer_axis_probe \
  test_finite_mass_qed_native_transfer_axis_receipt \
  test_finite_mass_qed_native_transfer_azimuth_geometry
```

## Supplemental pointwise controls

For a direct attribution of the original 12→18 azimuth change at fixed
momentum, freeze medium cosine and radial-energy order and restore only
the coarse azimuth order, using `finite_mass_qed_native_transfer_coarse_azimuth.py`
with the results directory and panel ID. Save these extra rows as
`coarse-azimuth-2.json` and `coarse-azimuth-227.json` in the receipt's
input directory before generating the final receipt.

At these fixed momenta the two transverse vertex denominators on
any sampled charged-energy and cosine node have the form
`L + B cos φ` and `R − B cos φ`. For a future timelike photon with
mass μ, the real-axis lower bounds are
`D+ ≥ μ(μ + 2M)` and `−D− ≥ μ(2m − μ)` if `μ < 2m`.
Both margins are positive here. The script
`finite_mass_qed_native_transfer_azimuth_geometry.py` records their
check against actual medium nodes and the corresponding simple-pole
Fourier decay factors. These factors are not bounds for the full
amplitude squared or any grouped rate.

At fixed energies the two spinors and the reduced vertex numerators
are affine in \(\cos\phi,\sin\phi\). Multiplying an amplitude by
both propagator denominators gives degree at most four; squaring and
summing gives degree at most eight. Reflection removes odd powers of
sine, leaving a polynomial of degree at most eight in cosine. This is
an exact-arithmetic statement; extracting the polynomial can still
amplify cancellation and roundoff.

The experimental denominator-cleared interpolation takes nine
transverse spin-sum samples at Chebyshev angles and predicts
independent full-kernel values at 48 reflected nodes (96 original
azimuth order). The double-precision variant missed the chosen
3 × 10⁻¹² pointwise tolerance at one large-energy event
(4.445 × 10⁻¹²); extended precision reduced the worst
held-out difference across the three selected events to
4.314 × 10⁻¹⁵. There is no integration-wide speed or
accuracy claim, and neither this interpolation nor the geometric
model is used in the running independent full bridge refinement.
To replay, run `finite_mass_qed_native_transfer_azimuth_interpolation.py results`
on a platform with actual extended precision.
