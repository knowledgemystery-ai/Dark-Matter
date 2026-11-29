"""Re-index the exact held-bath trajectory under one explicitly hypothetical width law."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_event_stage import M, Trial
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_q_first_receiving_flow_receipt import rd

STATIC='d5c6dd84b7dba0fdce781c3c414c65b416fe888a351e60f470f451dee873dd54'
EARLY='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
REF={50:'4e5a69062d0f33bbeac7288e4f203952e56efd13ea3b1c828169601824bf3547',
     90:'05082329ee1e366934c50fcedc4083487166c6a3a7d31a646644e69cdf720df8'}


def replay(tag,steps,early,late,terminal):
    ratio=tag/100;k=Trial(M*ratio);A=FactorizedStage(k);n=k.nq
    h=.02/steps;grel=1-ratio**2
    targets=[int(round(x*grel/h)) for x in (.01,.02)]
    if any(abs(i*h-q*grel)>5e-17 for i,q in zip(targets,(.01,.02),strict=True)):
        raise ArithmeticError('Use exact original time grid points for width rescaling')
    y0=k.seed();y=y0.copy();E=G=0.;rows=[]
    lo,hi=k.edges[:-1],k.edges[1:]
    p=np.maximum(np.minimum(hi,.003)**3-lo**3,0)/(hi**3-lo**3)
    for j in range(1,steps+1):
        u,e,g,d=A.step(y,h);v,ee,gg,dd=A.step(u,h);y=(y+v)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg)
        if j in targets:
            i=targets.index(j);N,C,dE=k.moments(y-y0)
            cut=float(np.dot(p,k.phi_volume*y[:n]))
            if max(abs(N-C),abs(dE-E))>2e-8*G:
                raise ArithmeticError('Exact accepted intermediate clocks must preserve both ledgers')
            baseline=(early,late)[i]
            rows.append(dict(reference_massless_clock=(.01,.02)[i],actual_massive_tGamma=j*h,
                    massless_reference_N=baseline,N_generated=N,cold_N_q003=cut,ratio_to_massless=N/baseline))
    if not np.array_equal(y,np.asarray(terminal)):
        raise ArithmeticError('Retain same constructor and step formula as exact published endpoint')
    return dict(steps=steps,width_ratio=grel,exact_endpoint_bitwise_match=True,clocks=rows)


def run(results):
    ea,_=rd(results/'one-to-two-q-first-flow-2026-11-28.json',EARLY)
    la,_=rd(results/'one-to-two-two-geometry-late-2026-11-28.json',LATE)
    e=ea['comparisons'][1]['clocks'][-1]['generated'];l=la['results'][0]['records'][-1]['n_generated']
    out=[]
    for tag,d in REF.items():
        r,_=rd(results/f'one-to-two-massive-donor-{tag}-fixed-flow-2026-11-29.json',d)
        s=r['cases'][-1];n=s['steps']
        a,_=rd(results/f'massive-donor-{tag}-2026-11-29/mass{tag}-n{n}.json.gz',s['raw_sha256'])
        if a['identity']['admission']!=STATIC:
            raise ArithmeticError('Admitted original trajectory required')
        out.append(dict(mass_ratio=tag/100,exact_fixed_width_receipt=d,**replay(tag,n,e,l,a['terminal_state'])))
    return dict(scope='Toy constant squared amplitude phase-space width ratio only, not a physical matrix element or abundance.',
                which='For massless scalar, p_star is proportional to 1-r^2; equal squared amplitude gives Gamma/Gamma0=1-r^2.',cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
