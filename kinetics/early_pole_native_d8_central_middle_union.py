"""The retained [3,8]e-6 union without any aperture-gap completion."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from early_pole_native_d8_middle_signed_comparison import above_below,net_box

DATE='2026-11-28'
CENTRAL_SHA='1810e610309c495ec61aa4e07360fc6484158eed0b9812aa87803590efc0b1ca'
OLDER_SHA='3ecce5c04b8ba6bd93a91a7ea6cc890683c1fb25c2bce89bad146b2309900c8c'


def add(x,y):
    if len(x)!=2 or len(y)!=2 or x[0]>x[1] or y[0]>y[1]:
        raise ArithmeticError('Only separate ordered interval endpoints can be added')
    a,b=F(x[0])+F(y[0]),F(x[1])+F(y[1])
    z=[above_below(a)[0],above_below(b)[1]]
    return z,int(a>0)-int(b<0)


def run(root,source,signs):
    paths=[root/f'early-pole-native-{n}-{DATE}.json'
           for n in ('d8-central-exact-chart-comparison','cold-exact-paired-bands')]
    raw=[p.read_bytes() for p in paths]
    if [sha256(v).hexdigest() for v in raw]!=[CENTRAL_SHA,OLDER_SHA]:
        raise ArithmeticError('Exact original central and five-band results are required')
    c,o=map(json.loads,raw)
    middle_bytes=source.read_bytes()
    m=json.loads(middle_bytes)
    s=json.loads(signs.read_bytes())
    n=s['held_photon_occupation']
    if (s['accepted_middle_receipt_sha256']!=sha256(middle_bytes).hexdigest() or
        n!=o['held_occupation'] or n!=m['n'] or n!=c['source_original_gate']['held_photon_occupation'] or
        m['q']!=s['q'] or c['q']!=[3e-6,5e-6] or s['q']!=[5e-6,8e-6]):
        raise ArithmeticError('Match the accepted same-held two-panel scopes without gaps or overlap')
    (band,)= [r for r in o['rows'] if r['q']==s['q']]
    by=[]
    for index,chart in enumerate(c['charts']):
        k=chart['level']
        if k not in (2,4,8):
            raise ArithmeticError('Unexpected chart')
        qmid=band[f'net_box_D{k}'] if k!=8 else m['held_net_middle_D8']
        union,b=add(chart['number_net_at_common_n_box'],qmid)
        z=dict(level=k,number_held_net_union_box=union,observed_number_sign=b)
        if k in (4,8):
            lo,hi=chart['moment_low_high']
            z['independent_gross_held_net_moment_unions']=[]
            for i,rr in enumerate(s['comparisons']):
                a,_=net_box([lo[i][0],hi[i][0]],[lo[i][1],hi[i][1]],F(n))
                u,t=add(a,rr[f'held_net_D{k}'])
                z['independent_gross_held_net_moment_unions'].append(dict(box=u,sign=t))
            ib=z['independent_gross_held_net_moment_unions'][0]
            if ib['sign']!=b or max(ib['box'][0],union[0])>min(ib['box'][1],union[1]):
                raise ArithmeticError('Independent weighted number intervals disagree')
        by.append(z)
    return dict(held_occupation=n,aperture=[3e-6,8e-6],exact_split=5e-6,
                by_level=by,scope='Two contiguous retained bands, exact held native charts. Nothing above 8e-6/below 3e-6 or in full physical support is inferred.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','source','signs'):p.add_argument(k,type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
