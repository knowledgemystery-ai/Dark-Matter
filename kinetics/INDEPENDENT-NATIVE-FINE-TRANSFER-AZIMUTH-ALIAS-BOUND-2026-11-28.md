# Exact-arithmetic azimuth midpoint envelope at the frozen native fine pole

This analytical control follows the archived two-point axis diagnostic.
It separates the azimuth discretization from cosine, charged radial
energy and scalar q. It bounds the azimuth truncation uniformly in
supported fixed-q events at the one frozen native fine pole. In particular,
34 evenly spaced full midpoint azimuth nodes (17 reflected evaluations)
give a relative azimuth-only bound of **5.914 × 10⁻⁶**. Order 32 gives
3.233 × 10⁻⁵; this particular envelope does not meet 3 × 10⁻⁵ there.
The order-24 bound is much looser than the two observed point differences.
This is an upper bound, not a model of actual errors.

## Propagator ratios

Let the photon momentum and energy be k and w, with invariant mass squared
2c = w² − k². Resolve the charged momentum relative to the oriented
transfer axis, with charged Lorentz energy E, mass m, longitudinal
fraction u, and axis angle θ to the photon. For each propagator the
magnitude of its constant part A before the azimuth term satisfies

- Parent: A/2 = wE + c − k p u cos θ.
- Daughter: A/2 = wE − c − k p u cos θ.

The azimuth amplitude satisfies |B|/2 = k p √(1−u²) |sin θ|,
with p = √(E²−m²). Writing a = wE ± c and r(E)=kp/a, we have
√(1−u²)|sin θ| + r(E)u cos θ ≤ 1 for r(E) ≤ 1, by
Cauchy–Schwarz. Hence |B/A| ≤ r(E). The parent bound is k/w.
For the daughter, (wE−c)² − (w²−c²/m²)(E²−m²) = (wm−cE/m)²,
with wE−c positive, so the daughter bound is k/√(w²−c²/m²).
Outward rational checks on this native pole and daughter mass give
both ratios less than 30800/45929.

## From propagators to the quadrature envelope

At fixed real event energies the spinors are affine in the two azimuth
harmonics and so are the reduced vertex numerators. The propagators are
affine too. Clearing both denominators leaves an amplitude polynomial
of trigonometric degree at most 4, hence a nonnegative squared numerator
P of degree at most 8. The remaining normalized denominator weight W
is the product of two factors of form (1+r cos φ)⁻² with |r| bounded
above by 30800/45929. Write r = 2ρ/(1+ρ²). Then |ρ|≤77/200,
and the positive majorants of the Fourier coefficients of W (for ℓ≥0)
are those of the product with both radii equal to 77/200, with absolute
sign:

    (1+ρ²)^4 Σ[k≥0] C(k+ℓ+3,3) C(k+3,3) ρ^(2k+ℓ)

This follows by expanding each reciprocal into powers of the positive
and negative harmonics and taking termwise absolute bounds. Since
|P̂ⱼ|≤P̂₀ and W≥(1+30800/45929)⁻⁴ on the real circle, the relative
midpoint error is bounded by twice the sum of these coefficient
majorants for ℓ≥N−8, times (1+30800/45929)^4. Indeed the aliases are
at multiples of N, and their windows ±8 are disjoint for N>16; summing
over the whole tail is conservative. Both series are bounded by
decreasing exact rational geometric tails, not by sampled extrema.
The proof also holds for positive sums of such azimuth diagnostics
with fixed event weights, but does not bound any signed cancellation.

The budget is only for the **azimuth component** of the integration.
It does not bound floating arithmetic, cosine/radial/scalar q
discretization, or a signed forward-minus-inverse result. The current
mesh-2 independent full run remains unchanged. No archived full bridge
or third-grid result is admitted by this proof.

Replay from kinetics/:
    python -W error finite_mass_qed_native_transfer_azimuth_bound.py results
    python -W error -m unittest test_finite_mass_qed_native_transfer_azimuth_bound
