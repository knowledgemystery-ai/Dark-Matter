# Pressure of the isolated homogeneous coherent comparison

The coherent limit also has a stress check independent of field
fragmentation. For the energy-matched oscillator in
m₀²φ²/2+λφ⁴/24, evaluate the canonical average over its exact
elliptic-function period. The homogeneous virial identity gives
2⟨K⟩ = ⟨φ V′(φ)⟩ and hence
ρ−3⟨P⟩ = m₀²⟨φ²⟩. Unlike the stationary particle Hartree
identity, this is a **cycle-averaged** statement. The cold
field at large amplitude is still radiation-like in the
background even if it has no spatial gradient.

On the tested snapshots the energy-matched coherent pressure
ratio is close to 1/3. When the quadratic and quartic potential
contributions at the turning amplitude are equal, the numerical
cycle-averaged pressure/energy is 0.1751. An independent
quadrature of the isolated rapid-oscillator action
J=∮π dφ, with a³J conserved adiabatically, gives an expansion
factor of about 1.0–1.13 × 10⁷ from these starting energies
to that chosen amplitude equality. It is not a prediction of
a physical transition time: the sector in the kinetic runs
is still driven, and the coherent field can fragment. No
perturbation sound speed follows from this average pressure.

~~~sh
python -W error early_pole_coherent_pressure_character_reference.py results/early-pole-spectrum-third-m06-2026-11-26.json.gz
~~~

[Cycle averages and action checks](results/early-pole-coherent-pressure-character-2026-11-26.json.gz).

## Numerical pressure readout correction (2026-12-01)

The same cycle virial identity implies directly `<P>=<V4>`, with
`V4=lambda*phi^4/24`. For a positive quartic coupling, subtracting two
nearly equal mean kinetic and potential energies loses the small positive
pressure in the harmonic limit even while the absolute virial check passes.
The reported ratio is therefore evaluated as
`(V4_at_turning_point/rho)*<cn^4>`. The original independent cycle
energy/virial/trace checks, action calculation and dynamics are unchanged.

At equal quadratic and quartic turning energies define A_eq=sqrt(12/lambda)*m.
For A/A_eq=1e-12, m=lambda=1 and order 96, the prior w=-6.1223664e-17
versus independent turning-point quadrature 3.75e-25; the corrected value is
3.7499999999999963e-25. At ratios 1e-10 and 1e-8 the old value was zero.
On 63 parameterized subtests the old code failed 17, the correction passed
all in normal and optimized Python (NumPy 2.3.5, SciPy 1.17.0). For the 39 mixed
cases the largest relative candidate/reference discrepancy was 1.20e-14.
Five historical archived snapshots (45 pressure values) replay exactly from
stored amplitudes using the old function; the maximum candidate difference
from the stored value is 1.23e-14. All other local old/new average fields
are identical. The historical compressed receipt is retained unchanged.

```sh
cd kinetics
python -m unittest -v test_early_pole_coherent_pressure_character
python -O -m unittest -v test_early_pole_coherent_pressure_character
```

This is a readout correction in the isolated, homogeneous, cycle-averaged
oscillator, not a new physical FRW/fragmentation model or a perturbation sound
speed result. Extreme underflow/overflow and invalid-input admission are not
addressed. No independent reviewer acceptance or full-suite pass is claimed.
