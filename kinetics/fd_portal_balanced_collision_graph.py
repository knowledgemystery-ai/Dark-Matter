"""Check equilibrium damping graphs of the balanced frozen vacuum collision operator."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.special import expit

from fd_portal_balanced_elastic_incidence import compress_elastic
from fd_portal_balanced_pair_incidence import remap
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import value
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from fd_portal_time_balanced_pair_elastic import elastic_polynomial
from sm_dark_entropy_exchange_reference import StandardModel


def graph(F,R,G,f):
    u=1-f
    W=G*f[:,None]*u[None,:]
    P=F*u[:,None]*u[None,:]
    back=R*f[:,None]*f[None,:]
    scale=max(W.sum(),P.sum())
    err=max(np.sum(abs(W-W.T)),np.sum(abs(P-back)))/scale
    if err>5e-13:
        raise ArithmeticError('Require a restored common Fermi fixed point')
    W=(W+W.T)/2
    P=(P+P.T)/2
    return np.diag(W.sum(axis=1))-W,np.diag(P.sum(axis=1))+P,W,P,float(err)


def run(eos,restart,n=128,fine=False):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact archived inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,pc,nodes,el,ec=((21,52,40),75.,192,28,42.) if fine else ((17,44,32),70.,168,22,35.)
    portal=PositivePortal(orders,tail=pc)
    c=CombinedExpansion(sm,portal,nodes)
    stop=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
    edge=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    V=2*D0**3/(3*np.pi**2)*np.diff(edge**3)
    cases=[]
    for x in (0.,stop/2,stop):
        T,e,l=c.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        E=np.hypot(mchi,D0*q*np.exp(-x))
        F,R=remap(E,*event_arrays(portal,T,np.exp(l)),T)
        G=np.zeros_like(F)
        for m in leptons:
            for a,b in elastic_rows(T,np.exp(l),m,el,ec):
                G+=compress_elastic(a,b,E,T,True)
        scale=np.exp(3*x)/H
        F,R,G=F*scale,R*scale,G*scale
        f=expit(-E/T)
        weight=V*f*(1-f)
        z=np.asarray([np.ones_like(q),E/T,expit(np.log(np.maximum(q,1e-200)/32.)/.18),
                      np.sin(q*.7),np.cos(q*.3)])
        d=z*(f*(1-f))
        A,B,W,P,res=graph(F,R,G,f)
        ej=elastic_polynomial(G,f,V,d)[1]*V
        pj=value(np.stack((F,R)),f,V,d)[1]*V
        reclose=max(np.max(abs(ej+z@A))/np.max(abs(ej)),
                    np.max(abs(pj+z@B))/np.max(abs(pj)))
        Nr=np.max(abs(A@np.ones_like(q)))/np.max(np.diag(A))
        if reclose>5e-12 or Nr>5e-12:
            raise ArithmeticError(('Independent log-odds derivative ledgers',reclose,Nr))
        wt=np.sqrt(weight)
        D=np.outer(wt,wt)
        Ae,Be=A/D,B/D
        damping=np.linalg.eigvalsh(Ae+Be)
        damping_e=np.linalg.eigvalsh(Ae)
        support=int(connected_components(W>0.,directed=False,return_labels=False))
        max_diag=float(np.max(np.diag(Ae+Be)))
        if min(damping.min(),damping_e.min()) < -2e-12*max_diag:
            raise ArithmeticError('Negative held damping eigenvalue beyond roundoff')
        v=z[:,None,:]-z[:,:,None]
        u=z[:,None,:]+z[:,:,None]
        dissip=.5*np.stack(((v*v*W).sum(axis=(1,2)),(u*u*P).sum(axis=(1,2))))
        rate=dissip/np.sum(weight*z*z,axis=1)
        graph_check=np.stack((-np.sum(ej*z,axis=1),-np.sum(pj*z,axis=1)))
        wide=float(np.max(abs(graph_check-dissip))/np.max(dissip))
        if wide>5e-12:
            raise ArithmeticError('Independent event quadratic forms fail')
        cases.append(dict(T=T,log_scale_offset=x,elastic_support_components=support,
                          pair_occupied_diagonal_pivots=int(np.count_nonzero(np.diag(P))),
                          volume_weight_min_max=[float(weight.min()),float(weight.max())],
                          equilibrium_reciprocity=res,derivative_relative_reclosure=float(reclose),
                          elastic_constant_null_error_relative=float(Nr),quadratic_form_reclosure=wide,
                          kinetic_normalization='diagonal V*f*(1-f); rates are per unit log a on held chart',
                          elastic_extreme_damping_per_log_a=[float(damping_e[0]),float(damping_e[1]),float(damping_e[-1])],
                          full_extreme_damping_per_log_a=[float(damping[0]),float(damping[1]),float(damping[-1])],
                          full_numerical_floor_2e_12_of_scale=float(2e-12*max_diag),
                          trial_rayleigh_by_channel=rate.tolist()))
    return dict(scope='Equilibrium Jacobian at held visible temperature, not a rate of cosmological freeze-out or a live mode.',
                eos_sha256=EOS,restart_sha256=PIN,n=n,pair_orders=list(orders),elastic_order=el,
                trials=['uniform chemical','E/T','smooth q>32','sin(.7q)','cos(.3q)'],
                row_channels=['elastic','pair'],cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=128)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
