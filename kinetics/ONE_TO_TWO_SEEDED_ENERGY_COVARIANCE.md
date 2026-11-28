# Why event-energy conservation does not imply deposited-energy conservation

The [seeded fixed-bath control](ONE_TO_TWO_PARTIAL_BURST_FIXED_BATH.md) finds an instantaneous daughter-energy source mismatch. This independently attributes it without subtracting two full nearly cancelling rates. Write a for the original parent occupation, p and c for the two daughter occupations, and bars for their receiving-bin interpolation averages. For the fully stimulated reaction, the four rates share the statistical factor S = a(1−c)+p(a−c). The barycentric deposit makes the interpolation mean of each receiving energy equal the event energy, but the S-weighted sum also contains two covariances. The scalar part is (a−c̄) cov(Eφ,p), and the charged part is −(a+p̄) cov(Eχ,c). For any two receiving bins with upper weight w, cov(E,f)=w(1−w)(E_hi−E_lo)(f_hi−f_lo). The diagnostic without stimulation uses its own statistical factors in the same identity.

The independent formula reproduces the saved discrepancy in every one of the 30 terminal states on three grids and two branches, with the direct comparator normalized by the sum of magnitudes of the two terms. On the finest original stimulated ξ=0.99 trajectory the terminal scalar and charged covariance rates are −0.000281729 and +1.80969965 in the fixed-bath code units. The charged receiving-bin term dominates this example. The empty seed has zero initial defect, while cooler or equal-temperature fermion prepopulation gives a positive initial charged covariance. These statements concern the realized discrete source, not the true event kinematics, a production fix or a cumulative energy error.

From `kinetics/`:

    d=2026-11-28
    python -W error one_to_two_seeded_energy_covariance.py \
      "results/fixed-bath-partial-burst-traces-$d" \
      "results/one-to-two-partial-burst-fixed-bath-$d.json.gz" |
      cmp - "results/one-to-two-seeded-energy-covariance-$d.json"
    python -W error -m unittest test_one_to_two_seeded_energy_covariance
