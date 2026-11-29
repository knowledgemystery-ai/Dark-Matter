"""Clock-only test for two illustrative unpolarized Dirac interactions."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_phase_width_remap import EARLY,LATE,REF,STATIC,rd
from one_to_two_massive_donor_event_stage import M,Trial
from one_to_two_factorized_capacity_stage import FactorizedStage

KINDS=('scalar','pseudoscalar')
CLOCKS=(.01,.02)


def spin_trace(r,kind):
    one=np.eye(2,dtype=complex)
    z=np.zeros((2,2),dtype=complex)
    pauli=(np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
    g0=np.block([[one,z],[z,-one]])
    g=[np.block([[z,s],[-s,z]]) for s in pauli]
    g5=1j*g0@g[0]@g[1]@g[2]
    v=np.eye(4) if kind=='scalar' else 1j*g5
    vbar=g0@v.conj().T@g0
    p=(1-r*r)/2
    traces=[]
    for n in ((1.,0,0),(0,0,-1.),(1/3,2/3,-2/3)):
        slash=(1+r*r)/2*g0-p*sum(x*y for x,y in zip(n,g,strict=True))
        a=np.trace((slash+r*np.eye(4))@v@(g0+np.eye(4))@vbar)/2
        if abs(a.imag)>1e-14:
            raise ArithmeticError('Spin-average is real')
        traces.append(a.real)
    sign=1 if kind=='scalar' else -1
    if not np.allclose(traces,(1+sign*r)**2,rtol=2e-13,atol=2e-15):
        raise ArithmeticError('Matrix trace disagrees with invariant spin average')
    return dict(width_ratio=(1-r)*(1+r)*(1+sign*r)**2,
                rest_frame_unit_coupling_trace_over_M2=traces)


def replay(tag,receipt,raw,base, short=False):
    r=tag/100
    k=Trial(M*r); A=FactorizedStage(k); n=k.nq
    steps=receipt['steps']; h=.02/steps
    lo,hi=k.edges[:-1],k.edges[1:]
    cut=np.maximum(np.minimum(hi,.003)**3-lo**3,0)/(hi**3-lo**3)
    source=k.seed(); y=source.copy()
    E=G=L=0.
    rows={}
    def rk(a,b):
        u,e,g,l=A.step(a,b);v,ee,gg,ll=A.step(u,b)
        return (a+v)/2,.5*b*(e+ee),.5*b*(g+gg),.5*b*(l+ll)
    clocks={(kind,i):tau*spin_trace(r,kind)['width_ratio']
            for kind in KINDS for i,tau in enumerate(CLOCKS)}
    if short:
        clocks={k:v for k,v in clocks.items() if k[0]=='pseudoscalar'}
    end=int(np.ceil((max(clocks.values()) if short else max(.02,max(clocks.values())))/h))
    for j in range(end):
        for key,tau in clocks.items():
            if key not in rows and tau<=(j+1)*h:
                delta=tau-j*h
                if not 0<delta<=h*(1+1e-10):
                    raise ArithmeticError('Clock outside current uniform step')
                state,de,dg,dl=rk(y,delta)
                N,C,dE=k.moments(state-source)
                gross=G+dg; netE=E+de; lim=L+dl
                rel=max(abs(N-C),abs(netE-dE))/gross
                if rel>2e-8 or min(state)<0 or max(state[n:])>1:
                    raise ArithmeticError('Invalid partial clock ledger or states')
                c=float(np.dot(cut,k.phi_volume*state[:n]))
                rows[key]=dict(reference_tGamma0=CLOCKS[key[1]],massive_tGamma=tau,
                        local_partial_step=delta,N=N,cold_N_q003=c,ratio_to_massless=N/base[key[1]],
                        max_absolute_count_energy_residual_over_gross=rel,limited_gross_fraction=lim/gross)
        y,e,g,l=rk(y,h);E+=e;G+=g;L+=l
        if not short and j+1==steps and not np.array_equal(y,np.asarray(raw['terminal_state'])):
            raise ArithmeticError('Original unbranched fixed-width endpoint must match bitwise')
    if len(rows)!=len(clocks):
        raise ArithmeticError('Not all requested clocks were sampled')
    return dict(steps=steps,source_raw_sha256=receipt.get('raw_sha256'),exact_endpoint_bitwise_match=not short,
                cases=[dict(kind=kind,clocks=[rows[kind,i] for i in range(2)])
                       for kind in (('pseudoscalar',) if short else KINDS)])


def run(results,tag):
    ea,_=rd(results/'one-to-two-q-first-flow-2026-11-28.json',EARLY)
    la,_=rd(results/'one-to-two-two-geometry-late-2026-11-28.json',LATE)
    base=[ea['comparisons'][1]['clocks'][-1]['generated'],la['results'][0]['records'][-1]['n_generated']]
    r=tag/100
    summary,_=rd(results/f'one-to-two-massive-donor-{tag}-fixed-flow-2026-11-29.json',REF[tag])
    rows=[]
    for c in summary['cases']:
        n=c['steps']
        raw,_=rd(results/f'massive-donor-{tag}-2026-11-29/mass{tag}-n{n}.json.gz',c['raw_sha256'])
        if raw['identity']['admission']!=STATIC:
            raise ArithmeticError('Admitted exact original trajectory required')
        rows.append(replay(tag,c,raw,base))
    drift=max(abs(f[k]/c[k]-1) for a,b in zip(rows[0]['cases'],rows[1]['cases'],strict=True)
              for c,f in zip(a['clocks'],b['clocks'],strict=True) for k in ('N','cold_N_q003'))
    short=[]
    if tag==90:
        short=[replay(tag,{'steps':s},None,base,short=True) for s in (32000,64000)]
    selected_a=(rows[0]['cases'][0],(short[0] if short else rows[0])['cases'][-1])
    selected_b=(rows[1]['cases'][0],(short[1] if short else rows[1])['cases'][-1])
    selected_drift=max(abs(f[k]/c[k]-1) for a,b in zip(selected_a,selected_b,strict=True)
              for c,f in zip(a['clocks'],b['clocks'],strict=True) for k in ('N','cold_N_q003'))
    if not selected_drift<.006:
        raise ArithmeticError(f'Selected time-pair clock drift {selected_drift} exceeds declared gate')
    return dict(mass_ratio=r,widths={k:spin_trace(r,k) for k in KINDS},massless_reference_N=base,
                largest_original_time_refinement_N_or_cold_relative_change=drift,
                selected_time_pair_N_or_cold_max_relative_change=selected_drift,replays=rows,short_refinements=short)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path);p.add_argument('tag',type=int,choices=[50,90])
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
