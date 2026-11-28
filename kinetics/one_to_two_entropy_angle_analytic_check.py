"""Analytic angular fraction reference for the positive backward soft source."""
import json
import math

import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_entropy_split_angle import geom, model, quadrature, reset


def exact_cold(y, threshold,m=.1):
    p,w=roots_legendre(y)
    p=13*(p+1); w=13*w
    E=np.hypot(p,m)
    # (E-p) is evaluated without cancellation; angular measure here is dmu/2.
    q_min=m*m/(2*(E+p))
    fre=np.clip((threshold-q_min)/p,0,1)
    ref=4/(2*math.pi**2)*p*p*w*(m/E)*expit(-E)
    return float(np.dot(ref,fre))


def run():
    base=model(2)
    per=[geom(base),*[geom(reset(model(2),*quadrature(j))) for j in (1,2)]]
    rows=[]
    for i,q in enumerate((.001,.003,.01,.1)):
        v=exact_cold(240,q)
        vals=[a['hot_cold_descriptors'][i]['positive_parent_gross_weight'] for a in per]
        rows.append(dict(cut=q,exact_angular_at_fixed_240_radial=v,values_global_split_ladder=vals,
            relative_error_global_split_ladder=[f/v-1 for f in vals]))
    return dict(scope='Angular measure of one spontaneous positive parent contribution, not a sign or an evolving spectrum.',
                measured_angle_count_global_split_ladder=[len(base.qphi)//240,*[len(quadrature(j)[0]) for j in (1,2)]],rows=rows)


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
