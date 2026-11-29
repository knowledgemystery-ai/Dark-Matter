# Independent fugacity uncertainty can hide bath calibration in number and heat

This extends the [known-fugacity joint offset test](FD_PORTAL_FLAVOR_JOINT_TEMPERATURE.md). Retain three fixed-kernel flavor weights and two shared logarithmic bath offsets, but now treat the reference fugacity parameter η as uncertain. A shared additive offset and an independent offset per state are different experimental assumptions. Bath and η parameters are expressed in units of 1e-4. The norms come from specified nominal currents, not an observed noise covariance.

## Profile the data, not the parameters

At probe i let J_i be the two-current Jacobian of the five common parameters and let e_i be the derivative with respect to that probe's own scaled η. For a common displacement x the measurement residual is J_i x + e_i Δη_i. The local least-squares fit of Δη_i subtracts the component parallel to e_i. Equivalently, keep the scalar projection onto the unit vector proportional to (e_i[1], −e_i[0]). This eliminates one independent current combination per probe. The code checks that the stacked projected norm equals the norm from explicit fitted linear Δη_i. For the nonlinear check it instead minimizes each probe's exact scaled number-and-heat residual over η, using a finer full-FD and elastic quadrature.

- If the six observed current components from the three selected probes share one additional η offset, all six local directions are resolved, but the smallest singular value drops to 9.44e-5. The finer-rule operator change is 9.90e-9.
- With an independent η offset per probe, the same three probes supply only three local combinations for five common parameters. Five probes are the algebraic minimum. Every tested five-of-six subset has rank five, with smallest singular values from 4.86e-5 to 1.08e-4. The six-probe value is 1.083e-4 versus a refinement change of 3.06e-9; the condition number is about 1.44e4 under these scales.
- In the weakest six-probe direction almost all displacement is in common shifts of both bath calibrations. Refitting η suppresses the first-order current change by a factor about 3,655. Exact finite steps of ±0.005 reproduce the leftover residual norm, about 5.42e-7 in these chosen units, versus 1.98e-3 when η is held known.

This is a local synthetic rank and near-degeneracy, not a physical constraint on temperature precision, not a demonstration of global uniqueness, and not a claim that independent fugacity offsets are the correct physical model. Independent constraints on the force points add information that a fixed-state, noise-free weight recovery does not test.

Run `OPENBLAS_NUM_THREADS=1 python -W error kinetics/fd_portal_flavor_eta_nuisance_profile.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`. The receipt contains both rule spectra, centered-step convergence, the explicit nuisance direction and the nonlinear test.
