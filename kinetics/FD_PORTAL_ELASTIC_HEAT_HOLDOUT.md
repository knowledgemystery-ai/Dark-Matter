# Check reciprocal heat witnesses between their fitted samples

Independently evaluate the old hard-bin and continuous bilinear
witnesses between adjacent points of their 129-point frozen heat
condition. On the old fitted points, maximum relative heat leakage
is 2.75e-12 and 1.38e-12, respectively. At the 128 interleaved
midpoints it is 9.35e-6 and 4.38e-8. The smooth witness has much
smaller off-grid leakage in this specific comparison.

Now impose the union of all 257 heat conditions using the same
integrated moments and unchanged ±1% box. The hard-bin and bilinear
warm shifts are respectively 0.066516% and 0.184337% of signed frozen
elastic warm. Maximum leakage at the fitted midpoints is below 2.52e-12.
At 256 new **held-out** midpoints the peaks are 9.23e-7 and 2.00e-9.
Neither result is a certificate of continuous heat equality, and
these are frozen rate stresses, not a live collision or scalar model.

The numeric tapes store the exact archived float arrays. Concatenate
the parts (numeric order) into NPZ files to recover both arrays.
The witness metadata preserves the original native JSON source digests.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_heat_union
python -W error kinetics/fd_portal_elastic_heat_holdout.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  kinetics/results/fd-portal-elastic-refined-union-witness-2026-11-29.json \
  kinetics/results/fd-portal-elastic-bilinear-union-witness-2026-11-29.json --panels 256
~~~
[Archived fitted and held-out traces and tape index](results/fd-portal-elastic-combined-heat-2026-11-29.json).
