# Exact threshold for positive momentum-resolved initial gain

A positive **event** and a positive **q-averaged** occupation derivative are different. For a vacuum decay with a fixed thermal mother and a zero-chemical-potential Fermi daughter with temperature ratio ξ, each scalar energy e has a symmetric untruncated parent-energy interval about (E_c=M e_star e/\mu^2). The vacuum event measure at fixed q has no extra parent-energy weight in this interval. The parent momentum cutoff can only clip its upper side. Let
`ξ_0 = 1 − μ²/(M e★)`.
Then ((E-e)/ξ_0=E_c+(E-E_c)/ξ_0).

For positive x the Fermi function f(x)=1/(exp(x)+1) is convex. Its pair sum f(E_c+d)+f(E_c−d) increases with d, while both arguments stay positive. In the symmetric parent-energy interval, the colder daughter at ξ₀ evaluates the same pair with d/ξ₀≥d. Hence the integral of f(E)−f((E−e)/ξ₀) is nonpositive. Cutting off the upper portion removes only positive contributions if the interval still includes E_c; if the cutoff is below E_c, every retained contribution is nonpositive. Increasing ξ further increases the donor occupancy, so cannot undo the inequality. At q→0 the interval collapses to E_c and the normalized gain sign is positive for ξ<ξ₀. If this collapsed parent energy lies strictly below the cutoff, as it does in both cases here, continuity gives an open q interval of positive gain for ξ<ξ₀. This is an exact frozen-spectrum criterion under the stated assumptions, not an all-time bound.

| Scalar μ/M at fermion .9 | Event allowance ξ* | Actual local integrated threshold ξ₀ |
| --- | ---: | ---: |
| .001 | .999994034 | .999989474 |
| .05 | .985993312 | .974025974 |

For the .05 scalar, the intermediate range .97403≤ξ<.98599 admits positive *events* but provably no positive q-integrated initial mode. This explains why the earlier finite search at ξ=.98 found none. Two independent quadrature orders and momentum scans reproduce both thresholds, with the optimal near-zero root also checked by the exact Fermi antiderivative when the interval is sufficiently wide. The proof does not extend to nonthermal seeds, additional matrix-element weights or a different parent distribution without checking the assumptions.

Reproduce the numerical witness with `python -W error kinetics/one_to_two_both_massive_seed_integrated_gain_threshold.py`.
