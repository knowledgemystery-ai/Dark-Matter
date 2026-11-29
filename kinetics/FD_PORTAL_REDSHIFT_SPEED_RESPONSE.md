# Endpoint squared speed is not fixed by count and kinetic energy

Extend the [first-order redshifted spectrum experiment](FD_PORTAL_REDSHIFT_FIRST_ORDER_SPECTRUM.md) by recording the count-weighted squared speed at the endpoint. For each event use its dark momentum redshifted to the endpoint and (v^2=p^2/(p^2+m_chi^2)) in units with (c=1). Pair production and removal use separate positive event weights; elastic scattering adds the outgoing and removes the incoming contribution. The optional `--speed` output leaves the existing three-moment reductions unchanged.

For the exact redshifted background, the initial comparison mean squared speed at the endpoint is 0.445343. The first-order spectral increment raises that mean by 0.000195447. An FD refit preserving precisely the same count and kinetic-energy increments predicts a change of 0.000333362 on its own matched baseline, 1.706 times larger. This complements the [high-momentum kinetic comparison](FD_PORTAL_REDSHIFT_MOMENT_ONLY_SPECTRAL_RESPONSE.md), where the refit underestimates the increment. The signs and sizes are different because squared speed approaches one while kinetic energy continues to increase with momentum.

These are differences in small finite increments, not a 71% change in total speed, an integrated free-streaming scale, or a structure-formation prediction. The dark component here has the 20 MeV mass of the restricted charged-lepton vacuum benchmark, not an 86 eV relic.

```sh
cd kinetics
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
prior=results/fd-portal-post-transition-direct-2026-11-29.json
python -W error fd_portal_redshift_first_order_pair_source.py eos-range.dat "$prior" --speed >/tmp/pair-speed.json
python -W error fd_portal_redshift_first_order_elastic_source.py eos-range.dat "$prior" --speed >/tmp/elastic-speed.json
python -W error fd_portal_redshift_speed_response.py /tmp/pair-speed.json /tmp/elastic-speed.json \
 results/fd-portal-redshift-moment-only-spectral-response-2026-11-29.json "$prior"
```
