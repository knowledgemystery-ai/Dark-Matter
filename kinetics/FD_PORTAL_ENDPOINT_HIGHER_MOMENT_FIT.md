# Adding pressure and squared speed does not recover the warm tail

Repeat the endpoint information projection with one or both of
the physical scalar moments p²/E (three times kinetic pressure
per particle) and p²/E² (squared speed), in addition to total
number and kinetic energy. Fit the collisionless reference,
frozen-source and live finite states separately on their exact
same control volumes. Fit no warm data; the smooth q>32 warm
observable is held out throughout.

At each state, orthonormalize the moment functions in the local
Fermi metric V g(1-g) of the two-moment fit. QR and the solver
Jacobian then match the specified physical moments without
testing unit-dependent raw conditioning as evidence of physics.
All fits remain monotone on the retained nodes and obey the
maximum-entropy relative-entropy identity.

| Matched moments | Fraction of live warm increment | Fraction of warm live-minus-frozen |
| --- | ---: | ---: |
| N, K | 6.00% | 3.07–3.08% |
| N, K, pressure | 41.21% | 27.05–27.07% |
| N, K, squared speed | 29.65% | 18.61–18.62% |
| N, K, pressure, squared speed | 37.45% | 27.57–27.58% |

The four-moment fit reduces the live shape relative entropy
from 0.02078 to 0.000382 nats per particle, a factor of about 54.
Nevertheless it estimates the held-out warm increment **worse**
than the pressure-only three-moment fit. Adding exact constraints
improves the global information distance, not every tail
functional. Unit changes and a manufactured generalized FD state
are checked independently. These two mesh results concern the
same retained endpoint of the late charged-lepton 20 MeV model;
they do not rule out a different closure or make a relic prediction.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_endpoint_higher_moment_fit
p=kinetics/results
python -W error kinetics/fd_portal_endpoint_higher_moment_fit.py \
  "$p/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz" \
  "$p/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz"
~~~

[Projection diagnostics](results/fd-portal-endpoint-higher-moment-fit-2026-11-29.json).
