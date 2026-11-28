# Common under-delivery of a frozen finite suppression vector

Take each prior certified shared vector at fixed cap 14 or 16.
Scale all eight components by 1−epsilon without retuning. For each
fixed numerical view and target margin rho, the symmetric form
moves by the exact positive-semidefinite direction P=Σ d_i R_i as
epsilon increases. The worst eigenvalue is monotone in epsilon.
All scaled vectors through epsilon=1 continue to obey the same
box, clock area and adjacent-variation restrictions.

Check strict negative-definiteness at the original vector and failure
when all suppression is lost. Exact bisection with rational 2×2
principal minors finds a strict pass and a non-pass separated by
2⁻⁷² for each of the two matrix views. The limiting lower and upper
endpoint values are then their separate minima across views.

| Prior fixed cap | Lost fraction at loss of strict negativity | Lost fraction at loss of strict margin 1e-6 |
|---:|---:|---:|
| 14 | about 21.7949 ppm | about 0.94430 ppm |
| 16 | about 33.5789 ppm | about 12.7286 ppm |

At the same clock ceiling the fixed cap-16 vector tolerates about
13.5 times as much uniform under-delivery at the specified 1e-6
margin. This does not optimize after perturbation or model independently
varying controls. It is an exact statement on two held numerical
matrix ledgers, not a physical control precision, EOS, or
continuum convergence result.

From kinetics/:

    python -W error fd_portal_entropy_common_calibration_radius.py results |
      cmp - results/fd-portal-entropy-common-calibration-radius-2026-11-28.json
    python -W error -m unittest test_fd_portal_entropy_common_calibration_radius
