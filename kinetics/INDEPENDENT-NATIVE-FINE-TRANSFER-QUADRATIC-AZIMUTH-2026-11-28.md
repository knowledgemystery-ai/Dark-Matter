# Transverse trace reduces the azimuth numerator degree to two

This tightens the previously conservative degree-eight Fourier tail
bound for the same frozen native fine pole, without changing its
propagator-ratio bound or the full bridge computation. The revised
bound for **28 full midpoint azimuth nodes** (14 exactly reflected
evaluations) is 5.914 × 10⁻⁶. At order 26 the revised bound
is 3.233 × 10⁻⁵. At order 34, already used on the two complete
test panels, the new sufficient bound is 3.357 × 10⁻⁸ on each
nonnegative contribution. These are exact-arithmetic truncation
bounds for azimuth only.

## The reduction

Let P and B denote the on-shell parent and daughter momenta, K the
fixed timelike photon and Q the scalar. Then T=P−B=Q−K is fixed at
fixed outer q, radial and cosine coordinates. The denominators are
D₊=K²+2P·K and D₋=K²−2B·K. For either pure transverse
polarization ε, K·ε=0 and the reduced two-arm vertex has common
Dirac matrix Γ = slash(K) slash(ε) for its non-scalar terms:
the numerator of the second arm contains −slash(ε) slash(K)=Γ.

Multiplying the vertex by both denominators gives a scalar part
a=2[(P·ε)D₋+(B·ε)D₊] and matrix part S Γ, with
S=D₊+D₋=2K·Q independent of the azimuth. Rewriting the scalar
coefficient as a=2[(P·ε)S−(T·ε)D₊] makes it affine in the first
azimuth harmonics, not quadratic.

Spin completeness replaces the two external spin sums by slash(P)+M
and slash(B)+m. In the squared numerator, the coefficient of a²
is 4(P·B+Mm), constant since T and the masses are fixed.
The interference traces with one Γ reduce (up to constants and sign)
to (B·K)(P·ε)−(B·ε)(P·K). This expression is affine because
B=P−T with fixed T. The term with two Γ has fixed matrices and
only one affine slash from each external momentum, so it has
degree at most two. Consequently the whole nonnegative squared
numerator is a trigonometric polynomial of degree at most two.
This argument is for the transverse rule and on-shell momenta;
it does not assume higher modes are small merely because they
are absent from a small canary.

Now use the existing exact rational absolute Fourier majorant of
the denominator weight, but take its tail from ℓ≥N−2 rather than
ℓ≥N−8. Aliases at multiples of N still have disjoint windows.
The independent archived high-precision canary at three native
events agrees: the norm of coefficients above order two, relative
to the constant term, is below 1.53 × 10⁻¹⁴ in every event.
The analytical degree bound does not depend on these samples.

This tightens one component of the budget. It does not cover
floating roundoff, cancellations in signed sums, or any radial,
cosine or scalar-q discretization. It does not accept the whole
bridge or change the original predeclared gate.

From kinetics/ run:

    python -W error finite_mass_qed_native_transfer_quadratic_azimuth_bound.py results
    python -W error -m unittest test_finite_mass_qed_native_transfer_quadratic_azimuth_bound
