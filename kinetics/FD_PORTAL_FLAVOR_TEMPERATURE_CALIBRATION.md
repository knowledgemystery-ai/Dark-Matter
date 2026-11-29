# A well-conditioned fixed-state flavor design can still be temperature-sensitive

Use the two archived number-null states that formed the best tested row-normalized design (.05 and .68825 GeV, dark/visible=.8). Generate exact synthetic pair-number and combined-heat measurements from weights (.8,1.15,1.2), a fixed vacuum propagator, and the exact specified temperatures and η. The dimensionless matrix at that calibration has condition 1.477 and recovers all three weights to rounding. No physical measurements or coupling inference enter.

Now hold the same synthetic observations and η fixed but rebuild the model at biased temperatures. Let (A) be the original row-normalized current matrix and (D=dA/d\epsilon) for a specified relative temperature perturbation. At exact zero baseline residual, the local unconstrained bias is `dw/dε=−A⁺ D w`. The numerical controls compare this derivative with smaller finite perturbations and refine both the FD and elastic integration. Large biases use an independently computed nonnegative least-squares fit as well as the unconstrained result.

A +0.01% error in visible temperature alone changes the fit from (.8,1.15,1.2) to about (.848,1.188,.860), leaving a scaled residual norm .0775. A +0.1% visible error gives a negative fitted tau weight if unconstrained; a nonnegative fit hits zero tau with an appreciable residual. The same common shift of both baths is less disruptive at the tested small perturbations. Since row norms are defined at the original test states, the residuals are in those numerical units, not observational significance.

Thus a well-conditioned solve in the weights does not remove uncertainty due to an incorrect force point. In a physical application temperatures, fugacity, mediator width and state selection would themselves need a model or independent constraints. This is a deliberate fixed-kernel calibration stress test, not a claim about errors in a physical measurement.

Run `python -W error kinetics/fd_portal_flavor_temperature_calibration.py kinetics/results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz`.
