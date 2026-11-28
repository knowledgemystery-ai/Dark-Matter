# The upper D8 number threshold is insensitive to the two held scalar donors

On each verified upper-aperture quadrature abscissa, the local held
number sign is the sign of n(F+fS)−fB. Positive angular
coefficients satisfy the archived affine identity F=B+S. The
observed exact-binary threshold can therefore be compared with

    n*(q) = f B / (F + f S) = f / (1 + (1+f) S/B).

The exact two expressions agree to relative error below 5e-22 on
all archived samples. This is algebraic agreement on these inputs,
not a bound on other numerical or physical errors.

The threshold increases and S/B decreases at **every adjacent
sample** within each of the two bins, separately in both meshes.
The measured coarse counts are 136 + 16; fine 272 + 32. In bin
26 their observed secants are [6.8757, 7.8190]e-5 after widening;
in bin 27 [7.1212, 7.6402]e-5. No samples across different bins
are interpreted as a derivative or pointwise threshold at the edge.
The computed sign tags exactly reproduce the previously archived
sampled reversal and both observed counts.

The two native donor values differ by a factor 53.4959, but with
the same exact angular coefficients interchanging these values
changes the threshold by **less than 6.895e-8 relatively** on
every old node. This follows from the saturation identity
1 − n*/(B/S) = F/(F+fS); its maximum observed value is below
7.026e-8. The within-bin threshold ramp is carried by S/B at fixed
scalar donor, not by a varying f in the observed bins. This is not
a claim about the causal effect of physical dynamics or angular
convergence. The quoted secants are finite differences at sampled
q, not bounds between samples or proof of a unique continuum root.

From kinetics/ with the original D8 upper archives:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    d=2026-11-28
    python -W error early_pole_native_d8_upper_neutral_threshold.py results \
      "results/early-pole-native-d8-upper-signed-nodes-$d.json" |
      cmp - "results/early-pole-native-d8-upper-neutral-threshold-$d.json"
    python -W error -m unittest test_early_pole_native_d8_upper_neutral_threshold
