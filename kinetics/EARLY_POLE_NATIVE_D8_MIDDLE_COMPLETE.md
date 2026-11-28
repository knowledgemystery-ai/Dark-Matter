# Paired D8 middle completed

Both original weighted middle meshes cover exactly 52 panels on the
shared interval q=[5,8] × 10⁻⁶. Archive 208 and 416 independently
bound quadrature nodes respectively, with exact reconstruction verified.
The original maximum paired per-component drift is 2.108 × 10⁻¹³,
well below the unchanged 6 × 10⁻⁵ gate. The complete summary
is compressed without losing the original per-node SHA listing.

At the fixed diagnostic photon occupation n=2.586253803697513 × 10⁻⁹,
the weighted middle **net number** is positive on both D4 and D8:
approximately +1.40657816 × 10⁻¹⁹ and +9.38589845 × 10⁻²⁰ respectively.
The matched D2 value is negative (about −5.93997950 × 10⁻¹⁸).
D8/D4 weighted gross number rates are 0.22825178 forward and
0.20108819 inverse. The inverse-to-forward ratio changes by a
factor 0.88099288, below the fixed-probe reversal threshold 1.06187124.
The independently reconstructed scalar-energy and centered-scalar-energy
net signs are also positive at D4 and D8.

Only the exactly adjacent central and middle apertures are combined:
the retained q=[3,8] × 10⁻⁶ number net is negative, positive, positive
on D2, D4, D8 (approximately −1.77133 × 10⁻¹⁶,
+8.82709 × 10⁻¹⁸, +3.70187 × 10⁻¹⁸). No upper-aperture gap or
other missing range is filled, and there is no claim over full or
physical support.

## Shape of the middle gross measures

The normalized forward and inverse mean momenta both rise from D2
to D4 and from D4 to D8, while the second increase is smaller in
all four weighted/raw channel combinations. The archived D8
direct node sums reclose the original moment ledgers; for the
older exact panel sets use support chords and Jensen bounds on
the centered-energy moments. Removing only the constant
scalar factors per exact panel changes the distribution, not its
within-panel mean.

Intervals below are outward rounded in units of 10⁻⁹ q:

| Gross measure | D4 minus D2 | D8 minus D4 |
|---|---:|---:|
| Weighted forward | [15.707, 21.644] | [11.165, 12.955] |
| Weighted inverse | [17.174, 23.084] | [12.806, 14.592] |
| Raw forward | [39.196, 45.044] | [26.017, 27.426] |
| Raw inverse | [42.008, 47.835] | [28.900, 30.299] |

This is a held-state numerical comparison: the decreasing increments
are observed in the exact two meshes, not a convergence theorem,
physical spectrum or self-consistent bath result.

From kinetics/:

    bash early_pole_native_d8_middle_replay_recipe.sh results
    python -W error -m unittest test_early_pole_native_d8_middle_checkpoint_pack test_early_pole_native_d8_middle_complete_archive test_early_pole_native_d8_middle_signed_comparison test_early_pole_native_d8_central_middle_union test_early_pole_native_d8_middle_first_q
