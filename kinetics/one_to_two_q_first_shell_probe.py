"""Static one-axis receiving-shell comparison using independent q-first event support."""
import json

import numpy as np
from scipy.special import expit

from one_to_two_entropy_angle_initial_ray import observe
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_frozen_seed import peak, spontaneous


def run():
    analytic=peak(.99)
    cold_source=spontaneous(.99,.001)
    r=[]
    for n in (100,150,180,240,360,480):
        k=build(2,receiving_n=n)
        th=k.gate()
        p=observe(k)
        q=k.qphi<.001
        w=k.rateprefactor*k.parent_fermi*expit(k.qchi/.99)
        e=float(np.sum(w[q])/cold_source-1)
        r.append(dict(receiving_shells=n,positive_qE_samples=len(k.qphi),
                      relative_peak_height_change=p['peak_gain_per_occupation']/analytic['rate_per_rest_decay']-1,
                      relative_peak_position_change=p['peak_q']/analytic['q_peak']-1,
                      initial_cold_source_rel_error=e,passes_3e_minus_5_cold_source_screen=abs(e)<=3e-5,static_moment_gates=th,uniform_scalar_ray=p))
    return dict(scope='Fixed seed at ξ=.99, no evolution. q/E subdivision follows receiving-shell boundaries; two point quadrature per piece. Compare a discrete shell peak to a continuous exact FD peak.',
                continuous_frozen_seed_reference=analytic,continuous_cold_source_under_q001=cold_source,receiving_shell_comparison=r)


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
