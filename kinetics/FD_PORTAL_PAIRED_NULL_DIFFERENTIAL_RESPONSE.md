# The response along a zero-current curve is not the fixed-fugacity response

The tests use the specified vacuum charged-lepton portal with exact FD factors and the archived finite-force null states. Here F is net pair-number current, Q_timelike is the associated energy moment, and Q_total adds elastic energy exchange. We adjust the dark reduced chemical potential η to keep one measured current zero, then measure the derivative of the other. These are two-bath local diagnostics. They are not diffusion coefficients inferred from an equilibrium model.

For a perturbation b and constraints F=0 and Q=0 respectively, the derivatives are

```text
dQ/db | F=0 = Q_b - Q_eta F_b/F_eta
dF/db | Q=0 = F_b - F_eta Q_b/Q_eta .
```

The tests compare those derivatives with two-sided finite re-solves of the actual number or energy roots. The timelike η and fixed-visible dark-temperature columns are evaluated by differentiating the vacuum FD event integrals; the common-temperature and elastic contributions are checked with centered differences. Two phase-space resolutions and two smaller thermal steps check the branch and the cancellations. The normalizers are the smooth positive finite secant moments W and M1, with the magnitude of elastic heat added to the energy scale where applicable. They are scale choices, not measured uncertainties. An initial comparison used absolute event currents, whose numerical integral changed between rules near a current sign change by several parts in 10,000 at 0.05 GeV and by roughly a percent at selected near-pole points even when the signed derivatives agreed. The smooth normalizers avoid that artificial numerical sensitivity.

At F=0 the exact finite timelike identity is Q_timelike=β A, where β=1/T_visible−1/T_dark and A is the energy variance times the positive finite secant weight. Holding the secant kernel fixed gives a useful negative control: along a common log-temperature change the rate derivative would be −β A, whereas at fixed visible temperature it would be A/T_dark. The actual derivative also changes the distribution and the number-null state. Keeping the exact identity does not justify freezing A.

At fixed visible temperature, retuning η to keep F=0 leaves 0.879% to 19.70% of the fixed-η timelike heat response across all six probes. The near-pole cold and hot fractions are 1.158% and 0.879%, respectively. The retuned elastic response is an additional contribution, not part of those percentages. For a common warming of both baths at fixed ratio, the timelike heat slope has the opposite sign to the fixed-secant prediction in all six cases; its magnitude is 9.31 to 15.94 times that prediction. In particular, weakening |β| does not guarantee weakening the heat current when the current-carrying populations change.

At Q=0 the reference constraint can mean Q_timelike=0 or Q_total=0; the tests deliberately compare these at different archived η values. No energy attributable to creation/annihilation is removed from the timelike heat definition. The fixed-total-heat number response opposes the fixed-η response at all six states. At 0.05 GeV with ratio 0.8, adding elastic heat changes the residual magnitude from 8.20% to 21.62% of the corresponding fixed-η number response. At the two near-pole states the residual magnitude after total-heat retuning is only 1.21% and 0.893%.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
source=results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz
python -W error fd_portal_iso_number_heat_response.py "$source"
python -W error fd_portal_iso_heat_number_response.py "$source"
```

These results establish only finite response of the specified model at the tested states. Neither a null current nor its derivative shows where a real cosmological population decouples.
