"""Compare exact massive live and held baths at two archived clocks."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_closed import MassiveClosed
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-29'
STATIC='a9d1b68f96b7fe60adb46fd36fe7a27a595542f263cd3fbc11bc745fc7324225'
WORKER='ca013aa0391bc4049a92791e28cef5bef264e90f92737e201164066b148a0a2d'
REF={50:'4e5a69062d0f33bbeac7288e4f203952e56efd13ea3b1c828169601824bf3547',
     90:'05082329ee1e366934c50fcedc4083487166c6a3a7d31a646644e69cdf720df8'}


def run(tag,raw,reference,packed=False):
    M=tag/100;A=MassiveClosed(M);k=A.k;n=k.nq;y0=A.seed()
    r,_=rd(reference,REF[tag]);cases=[]
    for c in r['cases']:
        s=c['steps'];p=raw/(f'masslive{tag}-n{s}.json'+('.gz' if packed else ''))
        j,h=rd(p);v=np.asarray(j['terminal_state']);i=j['identity']
        if (i['steps'],i['parent_shells'],i['configuration'],i['static_sha256'],i['source_sha256']['one_to_two_massive_donor_closed_flow.py'])!=(s,216,[180,.02,2000,len(k.wp),M],STATIC,WORKER):
            raise ArithmeticError('Use only the original admitted matched massive closed trajectory')
        if v.shape!=(576,) or not np.isfinite(v).all() or min(v)<0 or max(v[n:])>1:
            raise ArithmeticError('Archived exact Pauli and scalar states')
        P,C,N,E=A.balances(v-y0);err=[abs(P+N),abs(C+N),abs(E)]
        if max(err)>2e-8*P or P!=j['clocks'][-1]['scalar_N']:
            raise ArithmeticError('Closed pair counts and all three energies must independently reclose')
        slope,z,g=A.derivative(v);q=k.qphi<.003
        masses=slope[:n]*k.phi_volume;lo,hi=k.edges[:-1],k.edges[1:]
        phi=np.maximum(np.minimum(hi,.003)**3-lo**3,0)/(hi**3-lo**3)
        total=masses.sum();cold=np.dot(masses,phi);direct=np.sum(z[q])
        if abs(total-z.sum())>4e-15*g.sum():
            raise ArithmeticError('Original direct event count and receiving count must reclose')
        out=[]
        for v,u in zip(j['clocks'],c['comparison'],strict=True):
            if v['tGamma']!=u['tGamma']:
                raise ArithmeticError('Exact matched time clocks only')
            out.append(dict(**v,held_parent_number=u['N_generated'],
                                closed_over_held=v['scalar_N']/u['N_generated']))
        cold_numbers=[x['scalar_N']*x['cold_q003'] for x in out]
        cases.append(dict(steps=s,raw_sha256=h,matched_clocks=out,closed_raw_budgets=err,
                          late_closed_total_slope=float(total),late_closed_cold_projected_slope=float(cold),
                          late_closed_cold_direct_slope=float(direct),cold_closed_number_endpoints=cold_numbers,
                          late_gross_limiter_fraction=j['gross_energy_limiter_fraction']))
    return dict(scope='Closed vs held parent at fixed relative donor temperature and prescribed width, no FRW or physical rate.',
                tag=tag,closed_static_receipt=STATIC,held_receipt=REF[tag],cases=cases,
                late_temporal_change=abs(cases[0]['matched_clocks'][-1]['scalar_N']/cases[1]['matched_clocks'][-1]['scalar_N']-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('tag',type=int,choices=(50,90))
    for k in ('raw','reference'):p.add_argument(k,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
