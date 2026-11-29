"""Separate local-volume projection effects from donor reconstruction at refined edges."""
import argparse
import json

import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_trial import pair_logits
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_cold_refinement import adapt, static
from one_to_two_q_first_frozen_seed import coefficient, peak, spontaneous


def hat_volumes(k):
    z=k.avg_q
    # Three-point Gauss exactly integrates q^2 times each linear deposition factor.
    lo,hi=z[:-1],z[1:]; x,w=roots_legendre(3)
    q=(lo[:,None]+hi[:,None]+(hi-lo)[:,None]*x)/2
    m=(hi-lo)[:,None]*w*q*q/(4*np.pi**2)
    v=np.zeros(k.nq)
    v[:-1]+=np.sum(m*(1-x)/2,axis=1)
    v[1:]+=np.sum(m*(1+x)/2,axis=1)
    return v


def run():
    ct=peak(.99);cp=ct['q_peak'];top=ct['rate_per_rest_decay']
    r=spontaneous(.99,.001)
    rows=[]
    for j in (1,2,4,8):
        k=adapt(j)
        z=static(k,r,top)
        i=int(np.argmax(k.avg_q==z['peak_q']))
        chi,_=pair_logits(daughter_seed(k,.99),k.ic,k.wc,False)
        fexact=expit(-k.qchi/.99)
        def moment(c):
            d=k.rateprefactor*(k.parent_fermi-c)
            lo=np.bincount(k.ip,weights=(1-k.wp)*d,minlength=k.nq)
            hi=np.bincount(k.ip+1,weights=k.wp*d,minlength=k.nq)
            return (lo+hi)/k.phi_volume
        vol=hat_volumes(k)
        if min(vol)<=0:
            raise ArithmeticError('All projection hats must have positive volume')
        ratio=vol/k.phi_volume
        cur=moment(chi); ex=moment(fexact)
        if abs(cur[i]/top-(1+z['peak_relative_height_error']))>2e-14:
            raise ArithmeticError('Archived projected response did not reproduce')
        ip=int(np.argmin(abs(k.avg_q-cp)))
        rows.append(dict(refinement=j,maximum_on_raw_projection_at_q=float(k.avg_q[i]),nearest_true_peak_q=float(k.avg_q[ip]),
             reported_peak_ratio=float(cur[i]/top),reported_ratio_at_nearest_true_peak=float(cur[ip]/top),
             original_continuum_ratio_at_reported_peak=float(coefficient(k.avg_q[i],.99)/top),
             analytic_hat_volume_over_cell_at_reported_peak=float(ratio[i]),
             analytic_hat_volume_over_cell_at_nearest_true_peak=float(ratio[ip]),
             direct_exact_donor_receiver_ratio_at_reported_peak=float(ex[i]/top),
             direct_exact_donor_divided_by_hat_volume_at_reported_peak=float(ex[i]/(top*ratio[i]))))
    return dict(scope='Static normalized hat-volume diagnostic. No renormalization is applied to the conservative solver.',
                peak_q=cp,peak_coefficient=top,comparison=rows)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
