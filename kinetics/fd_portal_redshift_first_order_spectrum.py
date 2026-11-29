"""Combine first-order pair and elastic projections without double-counting dark number."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from timelike_portal_onsager_coverage_reference import mchi

PAIR='aed702ad7505fc80c6c66aa6c453504ed65d52840934fa6a9e3569e6c9456840'
ELASTIC='5b47d453cbd8c6d335bdf86c7902daa40c75b83c5a898228cc00d1fe6f623784'


def run(pair,elastic):
    raw=[p.read_bytes() for p in (pair,elastic)]
    if [sha256(b).hexdigest() for b in raw]!=[PAIR,ELASTIC]:
        raise ValueError('Need exact positive pair and signed elastic projections')
    a,b=map(json.loads,raw)
    for k in ('prior_sha256','eos_sha256','start_x','end_x','smooth_thresholds_in_restart_p_over_dark_T','log_transition_scale'):
        if a[k]!=b[k]:
            raise ArithmeticError('Mismatched clocks, cuts or rate inputs')
    pp=np.asarray(a['rates_per_original_dark_count'])
    elastic_net=np.asarray(b['spectrum_net_per_original_count'])
    net=pp[0]-pp[1]+elastic_net
    base=np.asarray(a['unchanged_background'])
    pb=pp.sum(axis=1)[:,0]
    activity=b['activity_per_original_count']
    number=net[:,0].sum()
    if abs(elastic_net[:,0].sum())>1e-13 or abs(number-(pb[0]-pb[1]))>1e-13:
        raise ArithmeticError('Elastic transfer cannot change dark count')
    if np.any(pp<0.) or np.any(pp.sum(axis=1)[:,1]>pp.sum(axis=1)[:,2]-mchi*pb):
        raise ArithmeticError('Each positive endpoint kinetic deposit is at most its local kinetic deposit')
    # Each production/removal event contributes its positive measure; an
    # elastic event moves one existing particle and has at most two units of
    # signed number-measure norm. No local cancellation is assumed.
    variation_limit=float(pb.sum()+2*activity)
    if not abs(number)<=np.sum(abs(net[:,0]))<=variation_limit:
        raise ArithmeticError('Projected number variation fails the total-variation bound')
    return dict(scope='First-order prescribed-shape correction only; not a nonlinear dark-sector evolution.',
                pair_receipt_sha256=PAIR,elastic_receipt_sha256=ELASTIC,
                prior_sha256=a['prior_sha256'],eos_sha256=a['eos_sha256'],
                smooth_thresholds_in_restart_p_over_dark_T=a['smooth_thresholds_in_restart_p_over_dark_T'],
                log_transition_scale=a['log_transition_scale'],clock=[a['start_x'],a['end_x']],
                perturbation_moments=a['moments'],base_number_and_endpoint_kinetic=base.tolist(),
                total_projected_per_original_count=net.tolist(),fractional_band_number_and_endpoint_kinetic=(net[:,:2]/base).tolist(),
                fractional_total_number_and_endpoint_kinetic=(net[:,:2].sum(axis=0)/base.sum(axis=0)).tolist(),
                max_l1_number_measure_perturbation_per_original_count=variation_limit,
                max_l1_number_measure_perturbation_per_carried_count=variation_limit/base[:,0].sum(),
                net_number_and_endpoint_kinetic=net[:,:2].sum(axis=0).tolist(),
                signed_elastic_contribution=elastic_net.tolist(),
                net_kinetic_above_smooth_q8=float(net[4:,1].sum()),
                fractional_kinetic_above_smooth_q8=float(net[4:,1].sum()/base[4:,1].sum()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pair',type=Path)
    p.add_argument('elastic',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
