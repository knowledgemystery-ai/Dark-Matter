"""Separate leading weak feedback by collision direction, partner and epoch."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import GAUSS, at_time, value
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_incidence import compress
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

FEEDBACK_PIN='9c5eb06bcffb9138678cc2e524b0db2a65c4753375a3974ce734067b14c01ba1'


def split(M,f,V,g):
    """Directional signed Jacobian tagged by cell gain/loss versus partner."""
    F,R=M
    u=1-f
    return np.array([[-g*(F@u), -u*(F@g)], [-g*(R@f), -f*(R@g)]])/V


def run_case(eos, inp, case):
    x0,T0,e0,l0,*_=inp['live'][-1]
    sm=StandardModel(eos)
    p=PositivePortal(tuple(case['orders']),tail=case['tail'])
    c=CombinedExpansion(sm,p,case['thermal'])
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    n0=evaluate(.9,0.,nodes=168)['n']
    norm=np.exp(3*x0)/n0
    n,nt=case['cells'],case['segments']
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
    f=expit(e0-np.hypot(mchi,D0*q)/D0)
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    V=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    pf=D0*q*np.exp(-end)
    k=pf**2/(np.hypot(mchi,pf)+mchi)
    pmat=np.stack((V,V*k,V*k*windows(q)[:,-1]),axis=1)*norm
    t=np.linspace(0,end,nt+1)
    def m(x):
        T,e,l=c.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        E=np.hypot(mchi,D0*q*np.exp(-x))
        return compress(E,*event_arrays(p,T,np.exp(l)))[:2]*np.exp(3*x)/H
    z=np.zeros_like(f)
    l=m(0); a=value(l,f,V,z)[0]
    both=[]; line=[]
    max_local=0.
    for x,y in zip(t[:-1],t[1:],strict=True):
        h=y-x; r=m(y); b=value(r,f,V,z)[0]
        piece=np.zeros((2,2,len(q)))
        for s in GAUSS:
            L=z+h*(a*s+(b-a)*s*s/2)
            M=at_time(l,r,s)
            s2=split(M,f,V,L)
            j=value(M,f,V,L)[1][0]
            e=float(np.max(abs(s2.sum(axis=(0,1))-j))/max(np.max(abs(j)),1e-300))
            max_local=max(max_local,e)
            if e>2e-12:
                raise ArithmeticError('Independent local Pauli splitting failed')
            piece+=h*s2/2
        both.append(piece@pmat)
        g=h*(a+b)/2
        line.append(g@pmat)
        z+=g
        l,a=r,b
    pieces=np.array(both); raw=np.array(line)
    S=pieces.sum(axis=0)
    total=S.sum(axis=(0,1))
    split_error=float(np.max(abs(total/np.array(case['core_tangent'])-1)))
    linear_error=float(np.max(abs(raw.sum(axis=0)/np.array(case['core_linear'])-1)))
    symmetry_error=float(np.max(abs(S[:,0,0]/S[:,1,0]-1)))
    if max(split_error,linear_error,symmetry_error)>2e-10:
        raise ArithmeticError(('Exact previous receipt or integrated count symmetry failed',
                               split_error,linear_error,symmetry_error))
    weighted=S.sum(axis=1)
    if not np.all(weighted<0.):
        raise ArithmeticError('Gross tangent tags no longer have the documented net signs')
    return dict(n=n,nt=nt,event_orders=case['orders'],dx=t.tolist(),direction_cell_tag_tangent_by_bin=pieces.tolist(),
                linear_bin=raw.tolist(),direction_cell_tag_total=S.tolist(),
                inverse_fraction_of_tangent=(weighted[1]/total).tolist(),
                partner_fraction_within_each_direction=(S[:,1,:]/weighted).tolist(),
                first_half_fraction_of_tangent=(pieces[:nt//2].sum(axis=(0,1,2))/total).tolist(),
                first_half_fraction_of_linear=(raw[:nt//2].sum(axis=0)/raw.sum(axis=0)).tolist(),
                maximum_local_closure=max_local,previous_total_closure=split_error,
                previous_linear_closure=linear_error,number_tag_symmetry_closure=symmetry_error)


def run(eos,restart,feedback):
    for path,pin in ((eos,EOS),(restart,PIN),(feedback,FEEDBACK_PIN)):
        if sha256(path.read_bytes()).hexdigest()!=pin:
            raise ValueError('Require exact pinned input: '+str(path))
    inp=json.loads(restart.read_bytes())
    a=json.loads(feedback.read_bytes())['cases']
    keys=('256-32','256-32-fine','256-64','256-128','512-128')
    rows={k:run_case(eos,inp,a[k]) for k in keys}
    return dict(scope='Dissect the exact lambda-squared term for fixed-chart positive pair deposition; not gross physical event fractions.',
                eos_sha256=EOS,restart_sha256=PIN,paired_feedback_sha256=FEEDBACK_PIN,
                directions=['production change','minus the inverse-removal change'],cell_tags=['target occupation','partner occupation'],
                moments=['number','endpoint kinetic','q>32 endpoint kinetic'],cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('eos','restart','feedback'):
        p.add_argument(name,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),separators=(',', ':'),allow_nan=False))
