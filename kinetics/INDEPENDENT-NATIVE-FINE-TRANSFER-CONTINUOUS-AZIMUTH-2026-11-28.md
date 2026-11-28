# Independent closed-form azimuth check on two native transfer points

For the same recovered quadratic P(t)=a+bt+dt² with t=cos φ,
there is a continuous angular reference without further spin sums
and without dividing by the difference of the two slopes.
The two denominators are 1+rt and 1+st. Put
u=√((1−r)(1+r)), v=√((1−s)(1+s)), H=u+v, and A=1+uv+rs.
The continuous mean of 1/[(1+rt)(1+st)] is G=A/(uvH).
This follows from the elementary divided difference of r/u, written
in a cancellation-free form; the expression also covers r=s.

Let M_j be the mean of t^j/[(1+rt)²(1+st)²]. Differentiating G
under the integral gives M₂=G_rs and
M₁=−[G_r+G_s+(r+s)M₂]/2. Multiplying by the original two unsquared
factors gives M₀=G−(r+s)M₁−rsM₂. Apply the result to obtain
the continuous mean aM₀+bM₁+dM₂. The implementation uses explicit
logarithmic derivatives and no finite differencing. The synthetic
tests include equal, opposite, nearly equal, near-zero slopes and
1,200 independently sampled nonnegative quadratics.

At the same two previously validated native fixed-q geometries,
the largest continuous-versus-N34 relative difference was
2.15 × 10⁻¹⁵ in the two gross channels before the crossing (panel 2),
and 4.40 × 10⁻¹² after it (panel 227). The latter is the inverse
channel; its corresponding gross-normalized net change is
3.99 × 10⁻¹³. These are far within the previously proved azimuth-only
bound for N34. Both evaluations preserve the same support and all
cosine and radial quadrature choices. The prior stock-based comparison
is replayed through its pinned same-point receipt.

This is a separate pointwise angular reference. Neither ongoing
N34 candidate nor original stock calculations are modified. It
does not establish complete bridge equivalence, outer-axis
accuracy, a wall-time improvement, or any physical rate.

From kinetics/:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error -m unittest test_finite_mass_qed_native_transfer_continuous_azimuth
    for j in 2 227; do
      python -W error finite_mass_qed_native_transfer_continuous_azimuth_canary.py results "$j" |
        cmp - "results/native-fine-transfer-continuous-azimuth-p$j-2026-11-28.json"
    done
