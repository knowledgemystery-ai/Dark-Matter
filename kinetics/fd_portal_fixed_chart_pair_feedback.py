"""Nonlinear fixed-chart timelike pair feedback and same-grid controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_incidence import compress
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import EDGES, windows
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

LAM=np.array([1.,2.,4.,8.])
PAIR_PIN='aed702ad7505fc80c6c66aa6c453504ed65d52840934fa6a9e3569e6c9456840'
GAUSS=(1+np.array([-1.,1.])/np.sqrt(3))/2


def at_time(left,right,t):
    """Convex interpolation on the positive event measure."""
    return (1-t)*left+t*right


def value(M,f,volume,d):
    """Positive-direction baseline and exact polynomial around the frozen state."""
    F,R=M
    u=1-f
    a,b=F@u,R@f
    source=(u*a-f*b)/volume
    v=d.reshape((-1,len(f)))
    Fv=v@F
    Rv=v@R
    lin=(-v*(a+b)-u*Fv-f*Rv)/volume
    quad=v*(Fv-Rv)/volume
    return source,lin,quad


def directed(M,f):
    F,R=M
    u=1-f
    return np.stack((u*(F@u),f*(R@f)))


def ssp_segment(left,right,f,volume,initial,h,substeps):
    """Nonautonomous SSPRK(3,3), including an actual forward-stage Pauli gate."""
    delta=initial.copy()
    max_fraction=0.
    def kick(d,t):
        nonlocal max_fraction
        M=at_time(left,right,t)
        occ=f+d
        if not np.all((occ>=0.) & (occ<=1.)):
            raise ArithmeticError('Stage leaves the Pauli box')
        A=(1-occ)@M[0]/volume
        B=occ@M[1]/volume
        tau=h/substeps
        ratio=LAM[:,None]*tau*(A+B)
        if np.max(ratio)>1.:
            raise ArithmeticError('No positive forward Euler stage on this time step')
        max_fraction=max(max_fraction,float(np.max(ratio)))
        # Same forward step as the convex occupation update, but accumulate
        # its increment directly to preserve the weak perturbation numerically.
        source,j,q=value(M,f,volume,d)
        return d+tau*LAM[:,None]*(source+j+q)
    for k in range(substeps):
        z1=kick(delta,k/substeps)
        z2=.75*delta+.25*kick(z1,(k+1)/substeps)
        delta=delta/3+2*kick(z2,(k+.5)/substeps)/3
    if not np.all((f+delta>=0.) & (f+delta<=1.)):
        raise ArithmeticError('SSP output leaves the Pauli box')
    return delta,max_fraction


def run_case(eos,archive,cells=256,segments=32,orders=(17,44,32),tail=70.,thermal=168,substeps=4):
    x0,T0,e0,l0,*_=archive['live'][-1]
    sm=StandardModel(eos)
    portal=PositivePortal(orders,tail=tail)
    chart=CombinedExpansion(sm,portal,thermal)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    n0=evaluate(.9,0.,nodes=168)['n']
    norm=np.exp(3*x0)/n0
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),cells+1))
    f=expit(e0-np.hypot(mchi,D0*q)/D0)
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    volume=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    pf=D0*q*np.exp(-end)
    K=pf**2/(np.hypot(mchi,pf)+mchi)
    w=windows(q)
    proj=np.stack((w.T*volume,w.T*(volume*K)),axis=-1)*norm
    left_x=np.linspace(0.,end,segments+1)
    def matrix(x):
        T,e,l=chart.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],chart.bath([e,l])['rho'])
        ep=np.hypot(mchi,D0*q*np.exp(-x))
        raw=event_arrays(portal,T,np.exp(l))
        # Retain parent-energy incidence only at the three held checks.
        z=compress(ep,*raw)*np.exp(3*x)/H
        checks=None
        if x in (0.,end/2,end):
            uu=1-f
            direct=directed(z[:2],f)
            daughter=direct@ep
            parent=np.array([uu@(z[2]@uu), f@(z[3]@f)])/2
            checks=((daughter-parent)/parent).tolist()
        return z[:2].copy(),checks
    y=np.zeros((6,len(q)))
    ssp=np.zeros((4,len(q)))
    analytic=np.zeros((2,len(q)))
    max_step=0.
    parent_checks=[]
    left,check=matrix(left_x[0]);parent_checks.append(check)
    zero=np.zeros((1,len(q)))
    for a,b in zip(left_x[:-1],left_x[1:],strict=True):
        right,check=matrix(b)
        if check is not None:
            parent_checks.append(check)
        h=b-a
        s0=value(left,f,volume,zero)[0]
        s1=value(right,f,volume,zero)[0]
        for t in GAUSS:
            L=analytic[0]+h*(t*s0+t*t*(s1-s0)/2)
            analytic[1]+=h/2*value(at_time(left,right,t),f,volume,L[None,:])[1][0]
        analytic[0]+=h*(s0+s1)/2
        def rhs(x,state):
            d=state.reshape(y.shape)
            source,j,k=value(at_time(left,right,(x-a)/h),f,volume,d[[0,2,3,4,5]])
            return np.vstack((source,j[0],LAM[:,None]*(source+j[1:]+k[1:]))).ravel()
        sol=solve_ivp(rhs,(a,b),y.ravel(),method='DOP853',rtol=2e-10,atol=3e-24)
        if not sol.success:
            raise ArithmeticError(sol.message)
        y=sol.y[:,-1].reshape(y.shape)
        ssp,step=ssp_segment(left,right,f,volume,ssp,h,substeps)
        max_step=max(max_step,step)
        left=right
    if np.any(f+y[2:]<0.) or np.any(f+y[2:]>1.):
        raise ArithmeticError('DOP solution leaves Pauli box at endpoint')
    poly_err=np.max(abs(y[:2]-analytic),axis=1)/np.max(abs(analytic),axis=1)
    if np.max(poly_err)>2e-12:
        raise ArithmeticError('Independent exact first/tangent polynomial ledgers')
    def summarize(state):
        return np.einsum('bi,jik->bjk',state,proj,optimize=True)
    L,T=summarize(analytic)
    change=summarize(y[2:]-LAM[:,None]*analytic[0])
    ssp_change=summarize(ssp-LAM[:,None]*analytic[0])
    P=np.stack((proj[:,:,0].sum(axis=0),proj[:,:,1].sum(axis=0),proj[-1,:,1]),axis=1)
    core=lambda u: u@P
    coreL=core(analytic[0])
    coreT=core(analytic[1])
    corrections=core(y[2:]-LAM[:,None]*analytic[0])
    ssp_corrections=core(ssp-LAM[:,None]*analytic[0])
    ssp_error=float(np.max(abs(ssp_corrections/corrections-1)))
    if ssp_error>.03:
        raise ArithmeticError(('SSP versus DOP small correction',ssp_error))
    return dict(
        cells=cells,segments=segments,orders=list(orders),tail=tail,thermal=thermal,ssp_substeps=substeps,
        end_x=x0+end, linear_per_original_count=L.tolist(), quadratic_tangent_per_original_count=T.tolist(),
        corrections_per_original_count=change.tolist(),ssp_corrections_per_original_count=ssp_change.tolist(),
        core_linear=coreL.tolist(),core_tangent=coreT.tolist(),core_corrections=corrections.tolist(),
        core_lambda1_feedback_fraction=(corrections[0]/coreL).tolist(),
        core_max_ssp_relative_feedback_error=ssp_error, max_ssp_forward_fraction=max_step,
        exact_time_tangent_scaled_error=poly_err.tolist(),held_directed_grid_minus_parent_fraction=parent_checks,
    )


def run(eos,restart,first,case):
    for path,pin in ((eos,EOS),(restart,PIN),(first,PAIR_PIN)):
        if sha256(path.read_bytes()).hexdigest()!=pin:
            raise ValueError('Require exact pinned input: '+str(path))
    old=np.asarray(json.loads(first.read_bytes())['net'])[:,:2]
    a=run_case(eos,json.loads(restart.read_bytes()),**case)
    u=np.asarray(a['linear_per_original_count'])
    a['linear_vs_direct_archive_core_fraction']=[
        float(u[:,0].sum()/old[:,0].sum()-1),
        float(u[:,1].sum()/old[:,1].sum()-1),
        float(u[-1,1]/old[-1,1]-1)]
    return a


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('eos','restart','first'):
        p.add_argument(name,type=Path)
    p.add_argument('--cells',type=int,default=256)
    p.add_argument('--segments',type=int,default=32)
    p.add_argument('--fine-events',action='store_true')
    p.add_argument('--substeps',type=int,default=4)
    a=vars(p.parse_args())
    case={k:a.pop(k) for k in ('cells','segments','substeps')}
    if a.pop('fine_events'):
        case.update(orders=(21,52,40),tail=75.,thermal=192)
    print(json.dumps(run(**a,case=case),indent=2,allow_nan=False))
