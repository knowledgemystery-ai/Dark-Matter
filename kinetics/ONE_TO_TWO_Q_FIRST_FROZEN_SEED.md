# An independent q-first reference for the frozen initial burst slope

The [backward-angle challenge](ONE_TO_TWO_ENTROPY_SPLIT_ANGLE.md) shows a strong angular ambiguity in the near-equal-temperature time evolution. Here only the initial continuous fermion FD distribution is used, with no depletion or time evolution. The original fixed mother bath has T=1, M/T=0.1, two massless daughter particles, parent momentum p≤26, and four mother degrees of freedom. This is a control against the [near-equal-temperature partial-burst idea](https://arxiv.org/html/2608.26709v1#A1.SS2), not a full reproduction.

At fixed scalar momentum q, the mother energy is in [q+M²/(4q), sqrt(26²+M²)]. For E=sqrt(p²+M²) and q=(E+pμ)/2, the radial and angular event measure p²(M/E) dp dμ/2 is simply M dE dq. The scalar occupation rate is therefore 4M/q² times the energy integral of the quantum factor. If the fermion daughter is held fixed at f_FD((E−q)/ξ), the coefficient of scalar occupation is the integral of f_FD(E)−f_FD((E−q)/ξ). With L(x)=log(1+e⁻ˣ) this is evaluated by differences of L at the integration endpoints; ξ=0 uses no second term. Independent direct E quadrature checks every positive reported maximum.

For ξ=.99 the numerically located peak is **q=0.0008637590**, with initial frozen gain **1066.97286** per rest rate. It is out of the direct support of the 120-angle rule, whose minimum over even continuously sampled mother momenta is **q=0.0009977838**. Minimizing the exact boost formula at the smallest angle node shows that 138 global angles still miss the peak, while 139 can reach it geometrically; that is not an accuracy guarantee. Depositing into a lower scalar bin cannot add a missing evaluation point. At equal initial parent/daughter temperature, every nonempty event has a nonpositive stimulated slope, even though spontaneous production can remain present if the boson population is absent.

The separately integrated positive spontaneous scalar source at q<.001 is 3.9115819 × 10⁻⁷ for an empty fermion daughter and 3.8212214 × 10⁻⁷ for ξ=.99. It uses the continuous original parent cutoff, unlike the [fixed radial node angle reference](ONE_TO_TWO_ENTROPY_SPLIT_ANGLE.md), and is not a late yield, a scalar distribution, or evidence that the split time evolution converges. Two exact outputs agreed; SHA-256 `9428a4ce4ec2c0bc607834e92db49ccfe77bb6b2fed3f27667db9e7eeb1247a1`.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_q_first_frozen_seed.py |
      cmp - "results/one-to-two-q-first-frozen-seed-$d.json"
    python -W error -m unittest test_one_to_two_q_first_frozen_seed
