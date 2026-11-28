# The conservative trial still has a large near-equal-temperature grid dependence

Extend the [separate capacity-limited event solver](ONE_TO_TWO_ENTROPY_EVENT_CAPACITY_LIMITER.md) to tΓ=0.01 with fixed daughter ratio ξ=0.99. Compare 4,000 and 8,000 numerical stages on each of three momentum/angular grids, with the same physical seed and original geometry as the [stock reference](ONE_TO_TWO_PARTIAL_BURST_FIXED_BATH.md). Compare q<0.1 using the same explicit fractional shell-volume rule in both runs.

| Daughter shells | Stock generated number / T³ | Conservative generated number / T³ | Cold share: stock → trial |
| ---: | ---: | ---: | ---: |
| 100 | 0.00011547 | 0.00081554 | 8.0% → 87.0% |
| 150 | 0.00482011 | 0.00636652 | 97.8% → 98.3% |
| 180 | 0.00608575 | 0.00609146 | 98.3% → 98.3% |

The observed max/min generated number across these configurations drops from about 52.7 to 7.81, but the residual spread is large and the middle result exceeds the finest. At the finest tested geometry the two formulations give nearly the same number at this age; the coarser change is large. Halving the time step moves each new number by less than 8 × 10⁻⁶ relative, including the coarser grid. The small removed gross-event budget does not by itself determine the error in a net collision. This controlled branch keeps positivity and independent number/energy accounting; it does **not** certify convergence of abundance or momentum shape, saturation, the physical freeze-in result, or replacement of the original solver. Momentum and boosted backward-angle resolution remain independent checks.

From `kinetics/`:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error one_to_two_entropy_limited_t01_receipt.py \
      "results/entropy-event-limited-t01-$d" \
      "results/fixed-bath-partial-burst-traces-$d" --packed |
      cmp - "results/one-to-two-entropy-limited-t01-$d.json"
    python -W error one_to_two_entropy_event_capacity_limiter.py 2 .99 8000 --age .01
    python -W error -m unittest test_one_to_two_entropy_limited_t01_receipt
