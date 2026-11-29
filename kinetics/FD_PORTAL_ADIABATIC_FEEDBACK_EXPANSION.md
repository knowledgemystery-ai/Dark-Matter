# The first feedback correction to a collision-off replay

At the archived x=1.20 restart, set all collision terms to zero to obtain the adiabatic reference. Introduce a mathematical multiplier λ that scales both full-FD collision channels together. It does not vary a physical mediator coupling or width. Use the three comoving variables U=(dark count, dark entropy, visible entropy), each divided by its own value at the restart. Without collisions U=(1,1,1) exactly. At any x reconstruct the visible temperature from its entropy and invert the dark count and entropy for the temperature and reduced chemical potential. The first-law identity checks the two separated entropy sources against the direct nonnegative total.

The exact formal dynamics then have the form dU/dx=λ R(x,U). If U=1+λu₁+λ²u₂+…, u₁′=R(x,1) and u₂′=(∂R/∂U)(x,1)u₁. The first term is the existing passive rate integral. The second uses only an independently centered directional derivative on the comoving chart, with no use of the full coupled solution during its evaluation. In each panel, an integrated Legendre interpolant of the passive rates determines u₁ at the Gauss nodes before evaluating u₂. Two root/difference steps, quadratures and phase-space resolutions check this calculation.

## Finite comparison

Between x=1.20 and x=2.16, the first-order estimate for the count adds 0.02621764 of the original comoving count. The second-order term subtracts 0.00037455 of that same count. The exact live increase is 0.02584524. Relative to the live result, the residual falls from 1.44% to 0.00829%, about 174-fold. In units of the original total entropy, the first term is 2.39814e-4 and the second is −1.05523e-5. The resulting absolute error improves about 34-fold. The independently refined second-order corrections agree to 2.54e-11 in these observable units.

An independent direct half-strength history gives a count increment of 0.01301545 and an entropy increment of 1.1730713e-4 in the same units. The errors after the second-order correction are 2.6542e-7 and 3.8071e-8. Relative to λ=1 they decrease by factors 8.07 and 7.91, consistent with the expected factor of eight for a cubic leading error. That check does not bound the remainder for arbitrary λ.

## Reproduction

Follow [the collision-off comparison](FD_PORTAL_QCD_WINDOW_SWITCH_OFF.md) for the normalized authors' EOS. Both the restart receipt and EOS are hash-checked. Use:

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
a=results/fd-portal-qcd-window-switch-off-2026-11-29.json
b=results/fd-portal-adiabatic-feedback-expansion-2026-11-29.json
python -W error fd_portal_adiabatic_feedback_expansion.py eos-range.dat "$a"
python -W error fd_portal_adiabatic_feedback_half_strength.py eos-range.dat "$a" "$b"
```

The approximation concerns this finite charged-lepton vacuum benchmark and this restart. It is not an error bound for arbitrary collision rates or a calculation of relic abundance.
