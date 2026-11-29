# Distinguish an event-level gain threshold from a resolved positive momentum mode

For an initially thermal daughter fermion with temperature ratio ξ, a positive event coefficient requires scalar energy share e/E_A<1−ξ. At the finite parent momentum cutoff, the minimum allowed share is (e★−β_max k)/M. Thus the event-level threshold is ξ*=1−(e★−β_max k)/M; at or above it the initial coefficient cannot be positive. Below it some events are allowed, but scalar occupation at a given q responds to the **integral** over parent energies, including the negative contributions. Neither result measures the finite-time scalar yield.

At m_D/M=.9 and scalar μ/M=.05, the exact event cutoff gives ξ*=.9859933. At ξ=.99 there are no positive events. At .985 and .98 some events allow gain, carrying 0.485% and 3.515% of the spontaneous source respectively, but the sampled and locally refined q search resolves no positive integrated mode. At .95, the positive-event region carries 22.0% of the spontaneous source and a positive integrated peak is resolved (about 38.58 per prescribed width). The light scalar μ/M=.001 provides a comparison, with ξ*=.9999940 and an already large positive local peak at ξ=.99.

The spontaneous source is independently integrated in q/E and in parent momentum/rest-frame angle; the positive-event shares use the angular cut, not the sign of a q-averaged result. The absence detected by a finite q scan must not be read as a proof that no narrow positive mode exists. The exact kinematic exclusion above ξ*, in contrast, is independent of the q scan. All temperatures and masses here are dimensionless laboratory inputs.

Reproduce with `python -W error kinetics/one_to_two_both_massive_initial_temperature_gain.py`.
