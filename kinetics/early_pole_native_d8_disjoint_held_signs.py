"""Compare only the two completed disjoint D8 apertures at the same held n."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from early_pole_native_cold_cross_factors import DATE

HASHES=('1810e610309c495ec61aa4e07360fc6484158eed0b9812aa87803590efc0b1ca',
        'becefac3e8633982e6d0c8dd18f12cd5d587ff4d56d85e375c454d8c6bc30bfb')


def boxes(Q,n):
    a,b=np.asarray(Q)
    if a.shape!=(3,3) or b.shape!=(3,3) or np.any(a<=0.) or np.any(a>b) or not np.isfinite([a,b]).all():
        raise ArithmeticError('Exact positive observed lower and upper moments required')
    roots=np.stack((a[:,1]/b[:,2],b[:,1]/a[:,2]),axis=1)
    net=np.stack((n*a[:,2]-b[:,1],n*b[:,2]-a[:,1]),axis=1)
    signs=(net[:,0]>0).astype(int)-(net[:,1]<0).astype(int)
    return dict(roots=roots.tolist(),net=net.tolist(),signs=signs.tolist())


def run(root):
    names=('central-exact-chart-comparison','upper-exact-comparison')
    raw=[(root/f'early-pole-native-d8-{k}-{DATE}.json').read_bytes() for k in names]
    if tuple(hashlib.sha256(x).hexdigest() for x in raw)!=HASHES:
        raise ArithmeticError('Expected byte-exact previously validated complete reference receipts')
    L,U=map(json.loads,raw)
    n=L['source_original_gate']['held_photon_occupation']
    if U['levels']!=[2,4,8] or L['q'][1]>=U['q'][0]:
        raise ArithmeticError('The two quantitative results must stay disjoint')
    low=[];high=[];out=[]
    for k,c,u in zip(U['levels'],L['charts'],U['native_weighted']['independent_observed_moment_low_high'],strict=True):
        if k!=c['level']:
            raise ArithmeticError('Mismatched observed charts')
        a,b=boxes(c['moment_low_high'],n),boxes(u,n)
        if a['signs']!=([-1]*3 if k==2 else [1]*3) or b['signs']!=[-1]*3:
            raise ArithmeticError('Previously held pattern unresolved after safe extrema')
        for i in range(3):
            for box,span in ((a,L['q']),(b,U['q'])):
                if box['signs'][i]>0:
                    low.append((box['roots'][i][1],k,i,span))
                else:
                    high.append((box['roots'][i][0],k,i,span))
        out.append(dict(level=k,central_weighted=a,upper_weighted=b))
    result=[]
    for columns in ((0,),(0,1,2)):
        u=max(v for v in low if v[2] in columns)
        v=min(v for v in high if v[2] in columns)
        if not u[0]<n<v[0]:
            raise ArithmeticError('Need nonempty common strict occupation interval')
        result.append(dict(moment_indices=list(columns),strict_n_interval=[u[0],v[0]],
                           lower_limit_level_moment_span=list(u[1:]),upper_limit_level_moment_span=list(v[1:])))
    return dict(central_q=L['q'],upper_q=U['q'],held_occupation=n,moments=['number','energy','centered_energy'],
                charts=out,common_pattern_corridors=result,accepted_comparison_sha256=list(HASHES),
                scope='Same held constant n and native-weighted moments over two disjoint admitted apertures. Not a middle, whole-band, physical occupation, or convergence result.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
