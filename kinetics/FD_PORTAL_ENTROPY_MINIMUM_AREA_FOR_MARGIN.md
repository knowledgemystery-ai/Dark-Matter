# Exact common clock cost for a prescribed held margin

Use the same archived finite 2×2 matrices from the two numerical
views, the same eight controls and adjacent-variation restrictions.
Instead of fixing the area and optimizing the shared margin, fix the
normalized margin at exactly 1e-6. Determine the smallest common
clock area that can certify it at separately selected caps.

A search produces a candidate shared control and several carried
directional constraints. The primal upper cost uses one exact binary
control that satisfies the box and variation bounds and strictly
passes both rational Sylvester checks at the target. For a lower cost,
sum the necessary directional and adjacent inequalities with
nonnegative rational weights to give K d ≥ b. The normalized
area w · d ≥ b + sum(min(w_i − K_i, 0)), since all controls are
within [0,1]. Rescale by the same original total clock width.
All reported bounds include their exact rational values; no floating
solver result alone is used as a proof.

| Variation cap | Minimum area, outward display enclosure | Compared with old fixed ceiling |
|---:|---:|---:|
| 12 | [1.54852516582e-5, 1.54852519901e-5] | Above by about 10.84 ppm |
| 14 | [1.54850691597e-5, 1.54850694916e-5] | Below by about 0.94 ppm |
| 16 | [1.54848866611e-5, 1.54848869931e-5] | Below by about 12.72 ppm |

The exact area gap is below 3.32e-13 for every tested value.
At the previous common clock ceiling cap 12 cannot attain the
target; caps 14 and 16 can. The signed comparison is a check on the
previous fixed-area arbitrary-cap enclosure. This is a finite numerical
optimization in two held matrix views, not a claim about physical
controls, arbitrary waveforms, or continuum dynamics.

From kinetics/ with the accepted inputs:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -W error fd_portal_entropy_minimum_area_for_margin.py results |
      cmp - results/fd-portal-entropy-minimum-area-for-margin-2026-11-28.json
    python -W error -m unittest test_fd_portal_entropy_minimum_area_for_margin
