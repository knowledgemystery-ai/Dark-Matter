"""Parse the complete replayed lower D8 original weighted coefficient boxes."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from early_pole_native_d8_lowest_weighted_run import bind, context, finish, panel

LOW = '37723fe26fda39ab498f600fd618daf2150a16639670db68eb2c36ce2b41a29d'


def run(root, plan, prior, canary_dir, canary_receipt, raw, accepted):
    b=accepted.read_bytes()
    if sha256(b).hexdigest()!=LOW:
        raise ArithmeticError('Use exact already accepted lower D8 canonical receipt')
    r=json.loads(b)
    p,_=bind(root,plan,prior,canary_dir,canary_receipt)
    result=finish(root,raw,p)
    if result!=r:
        raise ArithmeticError('Freshly restore and reclose the original lower D8 reduction')
    n=F(r['held_n'])
    a=[[panel(root,m,raw/f'mesh{m}',j,context_item,False)[0]
        for j in r['exact_ids']]
        for m in (1,2) for context_item in (context(root,p,m),)]
    values=[]
    for j, net in enumerate(r['net_weighted']):
        B=tuple(sum(F(f((v[j,1],w[j,1]))) for v,w in zip(*a,strict=True)) for f in (min,max))
        D=tuple(sum(F(f((v[j,2],w[j,2]))) for v,w in zip(*a,strict=True)) for f in (min,max))
        if min(*B,*D)<=0 or [str(n*D[0]-B[1]),str(n*D[1]-B[0])]!=net['exact']:
            raise ArithmeticError('The exact held bounds must reclose with positive coefficients')
        values.append(dict(moment=j,inverse_exact=list(map(str,B)),slope_exact=list(map(str,D)),
                           neutrality_exact=[str(B[0]/D[1]),str(B[1]/D[0])]))
    return dict(q=r['q'],level=8,same_held_occupation=r['held_n'],bands=values,low_exact_sha256=LOW)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('root','plan','prior','canary_dir','canary_receipt','raw','accepted'):
        p.add_argument(key,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
