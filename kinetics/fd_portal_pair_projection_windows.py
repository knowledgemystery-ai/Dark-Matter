"""Held, directed momentum-band accuracy of the positive pair projection."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_projection_core import deposit
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import EDGES, directional_table, windows
from fd_portal_redshifted_shape_vs_fd import PIN
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def kinetic(p):
    return p*p/(np.hypot(p,mchi)+mchi)


def moments(Wa,Wb,Ka,Kb,array):
    """Independently accumulate two actual event daughters in each window."""
    return np.stack((array@(Wa+Wb), array@(Ka[:,None]*Wa+Kb[:,None]*Wb)),axis=-1)


def mesh_samples(portal,T,D,D0,dx,end,f,cells):
    ea,eb,up,down=event_arrays(portal,T,D)
    pa=np.sqrt(np.maximum((ea-mchi)*(ea+mchi),0.))
    pb=np.sqrt(np.maximum((eb-mchi)*(eb+mchi),0.))
    qa,qb=pa*np.exp(dx)/D0,pb*np.exp(dx)/D0
    fa,fb=f(ea),f(eb)
    direct=np.array([up*(1-fa)*(1-fb),down*fa*fb])
    wa,wb=windows(qa),windows(qb)
    ka,kb=kinetic(pa*np.exp(dx-end)),kinetic(pb*np.exp(dx-end))
    full=moments(wa,wb,ka,kb,direct)
    reference,_=directional_table(portal,T,D,f,dx,end,D0)
    check=float(np.max(abs(full/reference[:,:,:2]-1)))
    if check>5e-11:
        raise ArithmeticError(('Independent original spectrum check',check))
    spectra=[]
    for size,limit in cells:
        q=3*np.sinh(np.linspace(0,np.arcsinh(limit/3),size+1))
        p=D0*q
        E=np.hypot(p*np.exp(-dx),mchi)
        keep=(ea<=E[-1])&(eb<=E[-1])
        kept=moments(wa,wb,ka,kb,direct*keep)
        outside=moments(wa,wb,ka,kb,direct*(~keep))
        d=np.array(deposit(f(E),E,ea,eb,up,down)[:2])
        w=windows(q)
        output=np.stack((d@w, (d*kinetic(p*np.exp(-end)))@w),axis=-1)
        if np.max(abs((kept+outside)/full-1))>5e-11 or np.max(abs(output[:,:,0].sum(axis=1)/d.sum(axis=1)-1))>5e-12:
            raise ArithmeticError('Positive support split and projected count closure')
        net=(output[0]-output[1])-(kept[0]-kept[1])
        spectra.append(dict(intervals=size,upper_q=limit,directed_band_bias=(output/kept-1).tolist(),
                            band_net_residual_per_gross=(net/(kept[0]+kept[1])).tolist(),
                            excluded_fraction_in_direct_band=(outside/full).tolist(),
                            directed_total_bias=(output.sum(axis=1)/kept.sum(axis=1)-1).tolist()))
    return dict(T_visible=T,dx=dx,max_original_kernel_disagreement=check,
                direct_number_and_endpoint_kinetic=full.tolist(),mesh=spectra)


def run(eos,restart):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact EOS and restart')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    D0=np.exp(l0); sm=StandardModel(eos)
    span=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    results=[]
    matched=round(512*np.arcsinh(96/3)/np.arcsinh(64/3))
    cells=((64,64.),(128,64.),(256,64.),(512,64.),(1024,64.),(512,96.),(matched,96.))
    for orders,cut,nodes in (((17,44,32),70.,168),((21,52,40),75.,192),((25,60,48),80.,208)):
        portal=PositivePortal(orders,tail=cut)
        chart=CombinedExpansion(sm,portal,nodes)
        rows=[]
        for dx in (0.,span/2,span):
            T,_,ld=chart.drift_chart([T0,e0,l0],dx)
            def f(E):
                pp=np.maximum((E-mchi)*(E+mchi),0.)
                return expit(e0-np.sqrt(mchi*mchi+pp*np.exp(2*dx))/D0)
            rows.append(mesh_samples(portal,T,np.exp(ld),D0,dx,span,f,cells))
        results.append(dict(portal_orders=orders,tail=cut,chart_nodes=nodes,rows=rows))
    spreads=[]
    fine_spreads=[]
    tail_spreads=[]
    ratios=[]
    for earlier,later in zip(results[:-1],results[1:],strict=True):
        for a,b in zip(earlier['rows'],later['rows'],strict=True):
            for c,d in zip(a['mesh'],b['mesh'],strict=True):
                delta=abs(np.array(c['directed_band_bias'])-np.array(d['directed_band_bias']))
                spreads.append(float(np.max(delta)))
                tail_spreads.append(float(np.max(delta[:,-1,1])))
                if c['intervals']>=512:
                    fine_spreads.append(float(np.max(delta)))
    for group in results:
        for row in group['rows']:
            tail=np.array([m['directed_band_bias'] for m in row['mesh'][:5]])[:,:,-1,1]
            if np.any(tail<=0.):
                raise ArithmeticError('Unexpected sign in held tail diagnostic')
            ratios.extend((tail[:-1]/tail[1:]).ravel().tolist())
    if (max(spreads)>6e-4 or max(fine_spreads)>2e-5 or max(tail_spreads)>5e-5
            or min(ratios)<3.75 or max(ratios)>4.25):
        raise ArithmeticError(('Tail refinement or event-rule disagreement',
                               max(spreads),max(fine_spreads),max(tail_spreads),min(ratios),max(ratios)))
    return dict(scope='Fixed-state held spectral source projection, no distribution evolution or bath change.',
                maximum_absolute_cross_rule_band_bias_spread=max(spreads),
                maximum_absolute_cross_rule_band_bias_spread_on_512_or_finer=max(fine_spreads),
                maximum_absolute_cross_rule_q_gt_32_kinetic_bias_spread=max(tail_spreads),
                q_gt_32_kinetic_mesh_doubling_reduction=[min(ratios),max(ratios)],
                eos_sha256=EOS,restart_sha256=PIN,directions=['production','inverse removal'],
                moments=['count','redshifted endpoint kinetic energy'],smooth_edges=EDGES.tolist(),rules=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),separators=(',', ':'),allow_nan=False))
