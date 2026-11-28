"""Compare six actual one-axis probes against the finest original configuration."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from one_to_two_partial_burst_control import STOCK, TIMES, kernel
from one_to_two_partial_burst_axis_probe import ARMS, BASE, XI

SEED_REFERENCE='9f9c190c02737cedb24d6a2d008c3ec6b8fd0c4ef1da1f86be2ac4d19829158a'


def rd(p):
    t=p.read_bytes()
    y=gzip.decompress(t) if p.suffix=='.gz' else t
    return json.loads(y),sha256(y).hexdigest()


def run(root,reference,packed=False):
    base,d=rd(reference)
    if d!=SEED_REFERENCE or base['source_sha256']!=STOCK or base['grid']!=list(BASE):
        raise ArithmeticError('Exact finest original seeded result required')
    b=base['cases'][0]['times']
    k=kernel(2)
    import numpy as np
    direct=k.qphi<.01
    g=dict(min_direct_scalar_q=float(k.qphi.min()),count_q_lt_0p01=int(direct.sum()),
           spontaneous_gross_rate_q_lt_0p01=float(np.sum((k.rateprefactor*k.parent_fermi)[direct])))
    out=[]
    for arm,cfg in ARMS.items():
        a,h=rd(root/(arm+'.json'+('.gz' if packed else '')))
        j=a['changed_axis'];p=a['trace']
        if not (a['grid']==list(cfg) and a['name']==arm and a['base_grid']==list(BASE)
            and a['source_sha256']==STOCK and [i for i,(x,y) in enumerate(zip(cfg,BASE,strict=True)) if x!=y]==[j]
            and p['xi']==XI and p['stimulated'] and p['tight'] is False
            and [z['time'] for z in p['times']]==list(TIMES)
            and (j!=0 or a['event_geometry']==g)):
            raise ArithmeticError('One original numerical resolution only; unchanged raw kinematics for daughter-grid probes')
        r=[]
        for t in (.01,.03,.06):
            i=TIMES.index(t)
            u=p['times'][i];v=b[i]; N=u['n_generated']; M=v['n_generated']
            if not 0<N or u['absolute_pair_defect']>2e-7*N:
                raise ArithmeticError('Positive seeded boson number and matched daughter increment required')
            r.append(dict(age=t,number=N,number_ratio_to_baseline=N/M,
                          cold_fraction=u['n_below_q_0p1']/N,
                          baseline_cold_fraction=v['n_below_q_0p1']/M))
        out.append(dict(arm=arm,axis=j,grid=list(cfg),uncompressed_sha256=h,
                        comparisons=r,event_geometry=a['event_geometry']))
    return dict(scope='One-axis fixed-model probes around original G180; measures sensitivity, not convergence.',
                original_fine_raw_sha256=SEED_REFERENCE,original_fine_event_geometry=g,probes=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('reference',type=Path);p.add_argument('--packed',action='store_true')
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
