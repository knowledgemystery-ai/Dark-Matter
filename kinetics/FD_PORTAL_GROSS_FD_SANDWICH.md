# Two-sided bounds on gross FD number and energy currents

For any timelike charged-lepton event, write the visible and dark pair occupations with their Boltzmann exponent factored out. For a bath particle with E≥m and reduced chemical potential η, both the ratio f(E)/exp(η−E/T) and the vacancy 1−f(E) equal 1/(1+exp(η−E/T)). Their common range is [1/(1+exp(η−m/T)), 1]. Visible η is zero; the corresponding dark mass and fugacity are fixed by the state.

Multiply the visible and dark mass floors for all four occupations or vacancies. For each lepton flavor this gives the same lower FD/MB factor in either reaction direction. The upper factor is one. The underlying spin-averaged phase-space probability is nonnegative, so the bounds apply both to event number and to the event energy moment. The forward MB integral is evaluated at the visible temperature; the inverse MB integral is evaluated at the dark temperature and multiplied by exp(2η). Two dark particles count per event, but the energy column already uses the total lab pair energy.

The per-flavor invariant integrals retain thresholds and the finite mediator width. The positive high-energy tails are bounded as in the [forward production budget](FD_PORTAL_POSITIVE_TAIL_BUDGET.md); for energy use K₀≤K₁ and an extra E+2T factor. Evaluating the lower MB side uses the truncated positive integral, not the upper tail bound. Both orders agree and the number upper side independently reproduces the existing one-sided MB code.

## Sign and scope

A positive forward lower bound minus the inverse upper bound is sufficient for net timelike input to dark. If the dark bath is also colder, elastic heat has that same direction. The sign can be bounded uniformly on a rectangular neighborhood: minimize the incoming MB term at the low visible temperature and the FD floor at the high visible temperature, high dark temperature and high dark fugacity; evaluate the inverse upper bound at the high dark temperature and fugacity. This uses monotonicity of the MB integral for the fixed positive phase-space kernel.

- The inequalities enclose both direct FD directions for both moments at 13 accepted live states from 145.50 to 47.67 MeV. They certify positive timelike number and energy input throughout each tested neighborhood (±0.002 in log temperatures (about ±0.2% in temperature), ±0.01 in η). The smallest number and energy margins, divided by the respective MB forward normalizers, are 0.00718 and 0.03130.
- On a **separate collision-off chart**, all 33 cold sample neighborhoods down to 10.7 MeV also pass. At the last chart state the affinity at the pair threshold is already +0.3665, so an eventwise one-direction argument no longer applies. Nevertheless the integrated bounds certify forward number and heat there; the direct FD inverse/forward ratios are 6.62% for number and 4.42% for energy.
- The collision-off chart provides test states, not a late interacting trajectory. Box results certify the inequalities inside each box; they do not establish that the actual trajectory stays in a union of boxes, or certify a whole time interval for the [conditional budget](FD_PORTAL_POSITIVE_TAIL_BUDGET.md). No abundance or freeze-out claim follows.

```sh
cd kinetics
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -W error fd_portal_gross_fd_sandwich.py \
  eos-range.dat results/fd-portal-post-transition-direct-2026-11-29.json
```
