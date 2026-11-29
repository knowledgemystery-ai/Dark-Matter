# Test whether the sampled heat result comes from a restricted rate basis

Split every momentum bin into two at its midpoint, keeping the same
exact frozen event quadrature, reference chart, reciprocal rate box and
sampled heat constraints. Now compare 12 and 24 bins per axis at 65
and 129 heat samples. An old witness lifts by giving all child bins
their parent's coefficient. Aggregating the fine raw integrals and
renormalizing each heat row recovers the original data. The two
optimizations use the same numerical row-residual and dual checks.

| Samples | 12-bin warm shift with local heat held | 24-bin warm shift with local heat held |
|---:|---:|---:|
| 65 | 0.075172% | 0.559060% |
| 129 | 0.000002289% | 0.361291% |

The 129-point result was nearly locked only in the restricted old
coefficient space. The refined basis permits a constructed 0.3613%
warm change while transferring less than 2.76e-12 of sampled local
heat activity. Active reciprocal columns rise from 231 to 878.
As before, this is sampled equality for a stipulated ±1% stress,
not a continuum uniqueness theorem, a physical error bar, or a
re-evolved solution.

The native refined tapes are split into raw compressed parts for
transport. Join each tape's parts in numeric order before decoding.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_elastic_refined_basis
python -W error kinetics/fd_portal_elastic_refined_basis.py "$EOS_FILE" \
  kinetics/results/fd-portal-post-transition-direct-2026-11-29.json \
  --segments 128 --split-bins --tape /tmp/refined-128.json
cat kinetics/results/fd-portal-elastic-refined-128-2026-11-29.json.gz.part* | gzip -dc >/tmp/archived-refined-128.json
~~~
[Witnesses and tape index](results/fd-portal-elastic-refined-basis-2026-11-29.json).
