# Pressure and squared speed as alternative third moments

Repeat the same prescribed first-order redshift experiment, adding a pressure projection for each event: p²/(3E) at the endpoint, in natural units. Pair gain and inverse loss contribute separately. For elastic scattering use the outgoing contribution minus the incoming one. This is a fermion momentum diagnostic on the held chart, not a new dark equation of state.

At low momentum pressure is close to two thirds of kinetic energy K. The independent third basis is therefore the positive remainder 2K/3 − p²/(3E) = K²/(3E), scaled by the reference temperature. The fitted exponent has a positive high-energy slope. Verify number, kinetic energy, and pressure in physical units after fitting before comparing held-out moments.

The exact pressure increment is 9.19258e-6 GeV per original dark count. The pressure-constrained fit recovers 92.61% of the kinetic-energy increment in the smooth q>8 window, versus 86.69% for the squared-speed fit. The pressure fit's held squared-speed numerator is about 2.29% below the direct value; the speed fit's held pressure increment is 0.57% above it. These are comparisons of small increments in one controlled source, not an argument that either third moment suffices for a full distribution or a structure calculation.

The new --pressure flag is an alternative to --speed. Default and speed outputs remain unchanged.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
prior=results/fd-portal-post-transition-direct-2026-11-29.json
python -W error fd_portal_redshift_first_order_pair_source.py eos-range.dat "$prior" --pressure > /tmp/pressure-pair.json
python -W error fd_portal_redshift_first_order_elastic_source.py eos-range.dat "$prior" --pressure > /tmp/pressure-elastic.json
python -W error fd_portal_redshift_pressure_closure.py /tmp/pressure-pair.json /tmp/pressure-elastic.json \
  results/fd-portal-redshift-three-moment-shape-2026-11-29.json "$prior"
```

## Mixing the two candidate constraints

As a separate stress test, constrain a weighted sum of squared speed and the pressure remainder, each divided by its own positive baseline moment. The tail increment recovered at remainder weights 0, 0.25, 0.5, 0.75, and 1 is respectively 86.69%, 81.57%, 100.99%, 94.30%, and 92.61% of the directly projected increment. Intermediate choices do not interpolate the predictions monotonically. At weight 0.5 the tail happens to agree to about 1%, while the held squared-speed increment is 2.66% low. That one fit is not evidence for an optimal universal weighting.

```sh
p=results; d=2026-11-29
python -W error fd_portal_redshift_mixed_pressure_speed.py \
 "$p/fd-portal-redshift-pair-pressure-projection-$d.json" \
 "$p/fd-portal-redshift-elastic-pressure-projection-$d.json" \
 "$p/fd-portal-redshift-pair-speed-projection-$d.json" \
 "$p/fd-portal-redshift-elastic-speed-projection-$d.json" \
 "$p/fd-portal-post-transition-direct-$d.json"
```

## Holding both pressure and speed fixed

A positive four-moment fit uses both extra constraints separately. Its four integrated increments agree with the directly projected number, kinetic energy, pressure and squared-speed numerator. Its prediction for the held tail is 105.87% of the directly projected kinetic increment, farther from the reference than the 50:50 mixture in this one example. In the intermediate smooth q≈2–4 window the fitted number increase is 1.754e-4 rather than the directly projected 8.362e-5 of the original number. An extra constraint does not guarantee a closer prediction in every momentum window.

The initial Gram matrix in the specified dimensionless basis has condition number about 2.21e5. The solver orthogonalizes that basis at an initial positive shape and checks the resulting physical increments. This improves the numerical solve; it does not give noisy moment measurements additional information.

Use the same five input arguments above with `fd_portal_redshift_four_moment_shape.py` to reproduce this comparison.
