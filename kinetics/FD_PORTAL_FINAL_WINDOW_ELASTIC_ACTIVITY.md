# Gross elastic activity is not the net heat current

For the positive charged-lepton elastic kernel, keep a single directed scattering event probability and record its zeroth, first and second powers of the transferred dark energy. The zeroth moment is the number of directed events. Both orientations appear in the existing antisymmetrized heat expression; its factor of one half is not used for the single forward orientation integrated over the whole domain. The directed first moment agrees with the existing heat result. The Cauchy bound on mean versus RMS energy transfer verifies the positive moment bookkeeping.

Evaluate these moments along the accepted 47.67–10.70 MeV trajectory. Dividing activity by H times the instantaneous dark fermion density gives the number of modeled portal scatterings per contemporaneous mean dark fermion per unit log(a/a_start). This integral is not a tagged-particle survival probability in an evolving population.

- The integrated frequency in this finite window is 2.7695e-4 per instantaneous mean dark fermion. It drops from 8.480e-4 to 7.694e-6 per unit log(a/a_start).
- The terminal mean dark energy gained per event is 8.330 MeV, compared with an RMS energy transfer of 17.915 MeV. These describe the tiny subset of modeled events, not the mean energy gain of each fermion.
- The electron share of the gross event rate rises from 66.36% to 99.81%. The two phase-space rules resolve the recorded moments to 1.91e-8 relative. Halving the stored time spacing changes the integral by 1.13e-8.

The small event exposure does not by itself justify the assumption of an internally thermalized dark bath. It also does not rule out thermalization by unspecified dark-sector collisions. No scattering channel has been added beyond the vacuum lepton benchmark.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_final_window_elastic_activity.py \
 eos-range.dat results/fd-portal-final-window-gross-number-2026-11-29.json
```
