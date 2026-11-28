# A direct backward-angle challenge to the early near-equal-temperature result

Hold all other numerical and physical settings fixed (180 daughter shells, 240 original parent points, ξ=0.99 and the independent conservative event solver). Replace the global decay-angle rule by positive composite Gauss quadrature on dyadic segments of z=(1+μ)/2 toward the backward direction. The implementation first exactly reconstructs the original event-coordinate and weight arrays when fed the original global nodes. It then checks angle normalization, the first two angular moments, capacity and event conservation independently for the split rules.

For each fixed parent momentum p, the positive spontaneous source fraction below scalar momentum q_c is known analytically: clamp((q_c−q_min)/p,0,1), with q_min=M²/[2(E+p)]. At q_c=.001 the global rule is **70.9% low** against this angular integral at the original radial nodes. Splitting the same 120 nodes is 1.24% low; 240 split nodes are 0.323% high. This checks only the starting positive source, not the total stimulated operator.

In a different direct test, take a uniform infinitesimal scalar perturbation while the seeded fermion distribution is unchanged. For exact event temperatures the local slope changes sign at qφ=(1−ξ)E. The three measured shell-slope peaks are about 4934, 1091 and 955 per unit occupation, although the sum of the positive shell-slope weights changes by under 0.1%. The independent finite perturbation reproduces the directional derivative. It is not a full vacuum Jacobian: the Bose odds interpolation need not be differentiable there in arbitrary directions. More accurate sampling of the gross soft source therefore does not imply a higher single-shell response. The measured concentration difference is a plausible numerical contributor, not a unique causal proof.

At tΓ=0.01, on the same 180/240 base, the global 120-point rule gives generated number 0.006091459 and ~98.3% cold by the common shell-mean q<0.1 cut. The split 120- and 240-point rules give 0.0001251277 and 0.0001251047, with ~15.2% cold. That is about 2.05% of the global-rule number. The two split results differ by only ~0.0185% at this fixed radial and daughter geometry; halving the time steps changes each reported curve by under 5 × 10⁻⁷ in count. Exact raw and packed archives reproduce the comparison. This directly challenges using the global-angle value as a robust early burst prediction. It is not a test of later saturation, other momentum grids, or cosmological production.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_entropy_angle_analytic_check.py |
      cmp - "results/one-to-two-entropy-angle-analytic-$d.json"
    python -W error one_to_two_entropy_angle_initial_ray.py |
      cmp - "results/one-to-two-entropy-angle-initial-ray-$d.json"
    python -W error one_to_two_entropy_angle_receipt.py \
      "results/entropy-event-split-angle-$d" \
      "results/entropy-event-limited-t01-$d" --packed |
      cmp - "results/one-to-two-entropy-angle-receipt-$d.json"
    python -W error one_to_two_entropy_split_angle.py 2 --steps 8000
    python -W error -m unittest test_one_to_two_entropy_split_angle
