"""Refine only a predeclared cold momentum band in the common receiving chart."""
import argparse
import json
import math

import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_entropy_angle_initial_ray import observe
from one_to_two_entropy_event_trial import model
from one_to_two_q_first_frozen_node_probe import event_digest
from one_to_two_q_first_frozen_seed import M, E_HI, Q_MAX, Q_MIN, peak, spontaneous
from one_to_two_q_first_geometry_fixture import build, parts, tiles

BAND=(.0004,.0021)
NOMINAL=180


def edges(factor):
    base=model(2).edges
    out=[base[0]]
    for a,b in zip(base[:-1],base[1:],strict=True):
        if b>BAND[0] and a<BAND[1]:
            out.extend(np.geomspace(a,b,factor+1)[1:-1])
        out.append(b)
    z=np.asarray(out)
    if np.min(np.diff(z))<=0:
        raise ArithmeticError('Monotonic grid refinement required')
    return z


def smooth_insert(old,band,extra):
    if not extra:
        return old
    ii=np.flatnonzero((old[1:]>band[0])&(old[:-1]<band[1]))
    i,j=int(ii[0]),int(ii[-1])+1
    n=j-i;x0,x1=np.log(old[[i,j]])
    g=2.*extra/n
    def F(t):
        return (1.+g/2.)*t-g*np.sin(2*math.pi*t)/(4*math.pi)
    from scipy.optimize import brentq
    u=np.array([brentq(lambda t:F(t)-v,0.,1.,xtol=1e-15)
                for v in np.linspace(0.,1.+g/2.,n+extra+1)[1:-1]])
    return np.r_[old[:i+1],np.exp(x0+(x1-x0)*u),old[j:]]

def adapt(factor,smooth=False,warm_extra=0):
    if factor==1 and not warm_extra:return build(2)
    if smooth:
        base=model(2).edges
        cold_extra=len(edges(factor))-len(base)
        e=smooth_insert(base,(.00022,.004),cold_extra)
    else:
        e=edges(factor)
    e=smooth_insert(e,(1.8,12.),warm_extra)
    k=model(2); k.edges=e;k.nq=len(e)-1
    a,b=e[:-1],e[1:]
    k.phi_volume=(b**3-a**3)/(6*math.pi**2);k.chi_volume=4*k.phi_volume
    k.qcentre=np.sqrt(a*b);k.avg_q=3*(b**4-a**4)/(4*(b**3-a**3))
    x,w=roots_legendre(2)
    qs,ws=tiles(parts(Q_MIN,Q_MAX,np.unique(np.r_[k.avg_q,.001,.003,.01,.1])),x,w)
    en=[];ps=[];ws0=[]
    for q,v in zip(qs,ws,strict=True):
        low=q+M*M/(4*q)
        ee,ww=tiles(parts(low,E_HI,k.avg_q+q),x,w)
        en.append(ee);ps.append(np.full_like(ee,q));ws0.append(ww*v)
    k.parentE=np.concatenate(en);k.qphi=np.concatenate(ps);k.qchi=k.parentE-k.qphi
    k.parent_fermi=expit(-k.parentE)
    k.rateprefactor=(4*M/(2*math.pi**2))*np.concatenate(ws0)
    k.ip,k.wp=k._interp_weights(k.qphi)
    k.ic,k.wc=k._interp_weights(k.qchi)
    if not np.all(k.rateprefactor>0):
        raise ArithmeticError('Positive quadrature only')
    return k


def remap(k, anchor):
    for name in ('qphi','qchi','parentE','parent_fermi','rateprefactor'):
        setattr(k,name,getattr(anchor,name))
    k.ip,k.wp=k._interp_weights(k.qphi)
    k.ic,k.wc=k._interp_weights(k.qchi)
    return k


def static(k,r,b):
    cold=k.qphi<.001
    s=float(np.sum((k.rateprefactor*k.parent_fermi*expit(k.qchi/.99))[cold]))
    if abs(s/r-1.)>3e-5:
        raise ArithmeticError('Keep independently admitted cold-source accuracy')
    gates=k.gate();q=observe(k)
    return dict(receiving_shells=k.nq,direct_event_count=len(k.wp),event_digest=event_digest(k),
        initial_direct_cold_source_rel_error=s/r-1.,static_quantum_and_moment_gates=gates,
        peak_q=q['peak_q'],peak_relative_height_error=q['peak_gain_per_occupation']/b-1.)


def run():
    a=adapt(1)
    r=spontaneous(.99,.001);b=peak(.99)['rate_per_rest_decay']
    anchor=adapt(8)
    rows=[]
    for f in (1,2,4,8):
        k=adapt(f)
        keep=np.isin(a.edges,k.edges)
        if not np.all(keep) or len(k.edges)-len(a.edges)!=(f-1)*(len(edges(2))-len(a.edges)):
            raise ArithmeticError('Change representation only by refining old cells touching the nominated cold band')
        row=static(k,r,b)
        row['subdivisions_of_existing_cells']=f
        row['on_common_refined_anchor']=static(remap(k,anchor),r,b)
        rows.append(row)
    return dict(scope='Static receiving-band intervention; common pure remapping and adapted events shown separately. Not finite convergence.',
        nominal_receiving_shells=NOMINAL,requested_band=list(BAND),common_anchor_event_sha256=event_digest(anchor),
        comparison=rows)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
