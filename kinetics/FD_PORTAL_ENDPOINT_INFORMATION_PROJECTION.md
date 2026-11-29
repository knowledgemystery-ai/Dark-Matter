# Number and energy do not close the retained warm spectrum

Take the archived late endpoint nodal occupations on their original
positive control volumes, after continuation to a visible chart
temperature of 9.8 MeV. Separately fit the collisionless reference,
the frozen-source update, and the finite nonlinear update with an
FD distribution `g=logistic(eta-K/T)`. Here K is the physical endpoint
kinetic energy, and eta is the intercept in that **kinetic** convention.
Each fit matches its corresponding total number and kinetic energy;
matching energy including rest mass is then equivalent.

This is the maximum Fermi entropy on the declared discrete support:
entropy is strictly concave in the interior, and `logit(g)` is affine
in the two constrained moments. Their exact matching implies
`S(g)-S(f)=sum_i V_i KL(Bernoulli(f_i)||Bernoulli(g_i))`.
The two ways of calculating this difference agree. The live fit has
T≈4.212 MeV and about 0.02078 nats of shape entropy deficit per
particle. The collisionless redshifted massive reference already
has ≈0.02051 nats per particle; this deficit is not an estimate of
entropy **produced** by collisions.

Measure the warm signal with the same smooth q>32 kernel and
kinetic weight redshifted to the original observable chart, even
though the occupations are sampled at the continued endpoint.
On the 512 and 1024 meshes, subtracting the corresponding free
reference gives a thermal warm increment only **6.00%** of the
projected warm increment. In the much smaller live-minus-frozen
warm contrast the FD fit retains **3.07–3.08%**. The full live warm
moment before reference subtraction is also underestimated;
these percentages refer specifically to *increments*. The two
constrained moments match to better than 7e−16 relatively, so a
fit tolerance cannot explain the loss of the warm signal. A
manufactured interior perturbation verifies that a shell change
can preserve both constraints and alter the tail.

This diagnoses the loss from a two-moment local thermal closure
for the late 20 MeV charged-lepton vacuum model only. It neither
replaces the direct nonlinear solution nor establishes a relic
prediction. Comparisons are made within the same nodal measure;
the exact original-event warm increments are recorded separately.

~~~sh
export PYTHONPATH=kinetics OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -W error -m unittest -v test_fd_portal_endpoint_information_projection
p=kinetics/results
python -W error kinetics/fd_portal_endpoint_information_projection.py \
  "$p/fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz" \
  "$p/fd-portal-nonthermal-endpoint-profile-1024-32-2026-11-29.json.gz"
~~~

[Nodal fit and matched-moment checks](results/fd-portal-endpoint-information-projection-2026-11-29.json).
