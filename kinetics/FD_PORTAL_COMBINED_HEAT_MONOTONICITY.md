# Positive timelike heat slope does not imply monotone combined heat

Hold both bath temperatures fixed and vary the dark reduced chemical potential η. In the timelike channel, dark-to-visible annihilation has two dark occupations, while the inverse term has two dark vacancies. Differentiating their difference at fixed physical momenta gives a strictly positive integrand for the net timelike number and energy tangents. The timelike result uses the analytic FD angular derivative rather than a subtraction of two rates.

Elastic scattering has one dark occupation and one dark vacancy. In either event orientation its derivative adds the same factor 1−f_in−f_out. After pairing reverse events, all signed heat contributions have the same direction for a fixed temperature imbalance. Thus |∂η Q_el|≤|Q_el|; the derivative of Q_el need not have the sign of the timelike derivative. The new optional tangent leaves the existing elastic heat return unchanged.

## Resolved counterexamples at finite force

In a finite scan of 25 bath pairs and seven η values per pair, thirteen coarse slope sign changes survive refinement and root solving. At T_visible=0.05 GeV and T_dark/T_visible=0.6, the combined slope is negative at η=−4: the timelike and elastic derivatives are approximately +2.12e-33 and −7.46e-33 in the model's energy-rate units. The summed heat has a stationary point near η=1.18763 and is negative there; both partial heats are negative. At all thirteen stationary points both heat contributions have this same sign. These are not extra zeros of the energy current.

At ten separately archived combined heat nulls lying on the sampled bath pairs, the total derivative is positive, at least 0.7806 of the sum of absolute channel derivatives with the tested rules. This gives a regularity check for those nulls only. The scan neither proves global root uniqueness nor counts all possible stationary points.

The analytic slopes at the selected minima agree with independent five-point differences to 6.40e-8 relative to the sum of absolute partial slopes; changing both phase-space rules changes the reported components by at most 3.11e-7 in the specified heat or slope scales. A too-small difference step in the very dilute corner lost precision from subtracting nearly constant rates, motivating the larger fourth-order symmetric control.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error fd_portal_combined_heat_monotonicity.py \
  results/fd-portal-nonlinear-nullclines-2026-11-27.json.gz
```

The setting is a fixed-temperature charged-lepton vacuum portal, not a dynamical decoupling or hadronic model.
