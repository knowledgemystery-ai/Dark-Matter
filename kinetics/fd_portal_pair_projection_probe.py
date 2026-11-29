"""Measure receiving-cell Pauli projection bias on a pinned late vacuum FD chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal, leptons, rule
from fd_portal_pair_projection_core import deposit, factorized_parent_defect
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN, phase
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def event_arrays(portal, T, D, by_flavor=False, spin_l2=True, visible_classical=False, energy_ceiling=None):
    """Positive bath-side event measures before dark Pauli factors."""
    if visible_classical and spin_l2:
        raise ValueError("Classical visible statistics has no spin quadrupole; set spin_l2=False")
    E, q, k, W, vi = portal.geometry(max(T,D))
    z, w = rule(portal.orders[2])
    z, w = (z+1)/2, w/2
    L2 = (3*z*z-1)/2
    spread=k*np.sqrt(vi)[:,None]
    if energy_ceiling is None:
        offset=k[:,:,None]*np.sqrt(vi)[:,None,None]*z/2
        dark_l2, dark_w = L2, w
    else:
        if not np.isfinite(energy_ceiling) or energy_ceiling<=mchi:
            raise ValueError("Require finite retained dark daughter energy above mass")
        room=2.*energy_ceiling-q
        cap=np.clip(np.divide(room,spread,out=(room>0).astype(float),where=spread>0.),0.,1.)
        angle=cap[:,:,None]*z
        offset=spread[:,:,None]*angle/2.
        dark_l2,dark_w=(3.*angle*angle-1.)/2.,cap[:,:,None]*w
    ea, eb = q[:,:,None]/2-offset, q[:,:,None]/2+offset
    gross = np.zeros((2,*ea.shape))
    components = np.zeros((len(leptons),2,*ea.shape)) if by_flavor else None
    for flavor, m in enumerate(leptons):
        use = E > 2*m
        fv = 1-4*m*m/E[use]**2
        v = vi[use]
        off = k[use,:,None]*np.sqrt(fv)[:,None,None]*z/2
        va,vb = (q[use,:,None]/2-off)/T, (q[use,:,None]/2+off)/T
        sp = ((2/3)*v*fv/(3-v-fv+v*fv/3))[:,None,None]
        amp = W[use]*((1+2*m*m/E[use]**2)*np.sqrt(fv))[:,None]
        for i, f1, f2 in ((0, -va,-vb),(1,va,vb)):
            if visible_classical:
                ang = np.exp(-q[use,:,None]/T) if i == 0 else 1.
            else:
                vis = expit(f1)*expit(f2)
                ang = (vis@w)[:,:,None]
                if spin_l2:
                    ld=L2 if energy_ceiling is None else dark_l2[use]
                    ang = ang + sp*(vis@(w*L2))[:,:,None]*ld
            field=amp[:,:,None]*ang*(dark_w if energy_ceiling is None else dark_w[use])
            gross[i,use] += field
            if by_flavor:
                components[flavor,i,use]=field
    if np.any(gross < 0) or np.any(ea < mchi) or np.any(eb < mchi):
        raise ArithmeticError('Expected positive quadrature and admissible daughter energies')
    out=(ea.ravel(),eb.ravel(),*[x.ravel() for x in gross])
    return (*out,components.reshape(len(leptons),2,-1)) if by_flavor else out


def probe(portal, T, D, D0, dx, occupation, cells, upper=64.):
    ea,eb,f,r = event_arrays(portal,T,D)
    fa,fb=occupation(ea),occupation(eb)
    exact=np.array([f*(1-fa)*(1-fb),r*fa*fb])
    parent=ea+eb
    inclusive=np.stack((exact.sum(axis=1),exact@parent),axis=1)
    phase_error=float(np.max(abs(inclusive/phase(portal,T,D,occupation)-1)))
    if phase_error > 2e-11:
        raise ArithmeticError('Independent inclusive event measure mismatch')
    out=[]
    for n in cells:
        q=3*np.sinh(np.linspace(0.,np.arcsinh(upper/3),n+1))
        pivots=np.hypot(mchi,q*D0*np.exp(-dx))
        occ=occupation(pivots)
        keep=(ea<=pivots[-1])&(eb<=pivots[-1])
        count_gold=exact[:,keep].sum(axis=1)
        gold=exact[:,keep]@parent[keep]
        leakage=(exact[:,~keep]@parent[~keep])/inclusive[:,1]
        fid,inv,V,_,G,_=deposit(occ,pivots,ea,eb,f,r)
        d,sharp=factorized_parent_defect(occ,pivots,ea,eb,f,r)
        reclose=max(np.max(abs(np.array([fid@pivots,inv@pivots])/V-1.)),
                    np.max(abs((V-G)-d)/gold))
        if reclose>1e-12 or not (d[0]>0. and d[1]<0.) or np.max(abs(abs(d)-sharp)/gold)>1e-13:
            raise ArithmeticError('Independent energy ledgers or monotone defect sign failed')
        g=(G-gold)/gold
        dp=d/gold
        total=(V-gold)/gold
        if np.max(abs(dp+g-total))>1e-12:
            raise ArithmeticError('Occupancy and projection defects must sum to the total')
        net_gold=gold[0]-gold[1]
        out.append(dict(
            intervals=n, exact_excluded_energy_fraction=leakage.tolist(),
            relative_pair_count_bias=(np.array([fid.sum(),inv.sum()])/(2*count_gold)-1).tolist(),
            relative_blocking_energy_bias=g.tolist(), relative_projection_energy_bias=dp.tolist(),
            relative_combined_directed_energy_bias=total.tolist(),
            relative_net_energy_bias=float((V[0]-V[1])/net_gold-1.),
            relative_net_projection_bias=float((d[0]-d[1])/net_gold),
            max_ledger_relative_error=float(reclose),
        ))
    return dict(T_visible=T,local_dx=dx,chamber_temperature=D,maximum_inclusive_error=phase_error,
                exact_inclusive_production_and_removal=inclusive.tolist(),grid=out)


def run(eos,restart):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact EOS and restart')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    D0=np.exp(l0)
    sm=StandardModel(eos)
    span=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    cells=(32,64,128,256,512)
    groups=[]
    for orders,cut,nodes in (((17,44,32),70.,168),((21,52,40),75.,192)):
        portal=PositivePortal(orders,tail=cut)
        chart=CombinedExpansion(sm,portal,nodes)
        rows=[]
        for dx in (0.,span/2,span):
            T,_,l=chart.drift_chart([T0,e0,l0],dx)
            def occ(E):
                momentum_sq=np.maximum((E-mchi)*(E+mchi),0.)
                return expit(e0-np.sqrt(mchi**2+momentum_sq*np.exp(2*dx))/D0)
            rows.append(probe(portal,T,np.exp(l),D0,dx,occ,cells))
        groups.append(dict(portal_orders=orders, portal_tail=cut, chart_nodes=nodes, rows=rows))
    comparisons=[]
    for a,b in zip(groups[0]['rows'],groups[1]['rows'],strict=True):
        keyset=('relative_projection_energy_bias','relative_net_energy_bias','relative_blocking_energy_bias')
        for c,d in zip(a['grid'],b['grid'],strict=True):
            err=max(float(np.max(abs(np.array(c[k])/np.array(d[k])-1))) for k in keyset)
            comparisons.append(err)
    ratios=[]
    for g in groups:
        for row in g['rows']:
            z=abs(np.array([v['relative_net_energy_bias'] for v in row['grid']]))
            ratios.extend((z[:-1]/z[1:]).tolist())
    if max(comparisons)>.025 or min(ratios)<3.6 or max(ratios)>4.4:
        raise ArithmeticError(('Unresolved event quadratures or failure to refine',max(comparisons),ratios))
    return dict(scope='Held local fixed late chart, timelike vacuum portal, no occupation evolution.',
                directions=['production','inverse removal'],inclusive_columns=['events','local total energy'],
                q_grid='q=3*sinh(uniform intervals through asinh(64/3))',eos_sha256=EOS,restart_sha256=PIN,
                maximum_relative_event_rule_spread_in_compared_biases=max(comparisons),
                net_energy_error_reduction_per_grid_doubling=[min(ratios),max(ratios)],
                quadratures=groups)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
