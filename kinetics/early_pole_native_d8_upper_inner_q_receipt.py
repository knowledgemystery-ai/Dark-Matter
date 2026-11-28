"""Certify the exact new two-q archive against its already frozen proposal."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from early_pole_native_d8_upper_inner_q_canary import digest,result,wire

PLAN='1aed6b382cdad6d1b5828eeb0bf4b21187a73e0518d1f4e605989b2784970117'


def run(plan,records):
    b=plan.read_bytes()
    z=json.loads(b)
    if digest(b)!=PLAN:
        raise ArithmeticError('Frozen exact new q brackets required')
    n=F(z['expected_profile_target']); f=F(z['same_bin_positive_donor'])
    values=[]
    for i,side in enumerate(('left','right')):
        p=(records/f'{side}.json').read_bytes()
        a=json.loads(p)
        v=a['record']
        if (v['contract']!=z or v['side']!=side or a['sha256']!=digest(wire(v)) or
                wire(a)+b'\n'!=p):
            raise ArithmeticError('Original canonical q-side byte and schema checks failed')
        terms=[list(map(F,u)) for u in v['raw_angular_values']]
        t=[result(x,f) for x in terms]
        A=[x+f*s for x,_,s in terms]
        B=[f*y for _,y,_ in terms]
        l,h=n*min(A)-max(B),n*max(A)-min(B)
        drift=max(abs(u/w-1) for u,w in zip(*terms,strict=True))
        if (list(map(str,(l,h)))!=v['exact_signed_bounds'] or
            list(map(float,t))!=v['thresholds'] or
            float(drift)!=v['observed_gross_max_relative_difference'] or
            v['passes_gate']!=(drift<=F('6e-5')) or
            v['sign']!=int(l>0)-int(h<0)):
            raise ArithmeticError('The archived angular result must independently reconstruct exact signs and thresholds')
        values.append(dict(side=side,q=z['inner_q'][i],thresholds=list(map(float,t)),exact_signed_bounds=list(map(str,(l,h))),
                           observed_gross_max_relative_difference=float(drift),sign=v['sign'],
                           passes_fixed_angle_component_gate=v['passes_gate'],exact_input_sha256=digest(p)))
    g,h=map(F,z['exact_prior_bracket'])
    u,v=map(F,z['inner_q'])
    if not g<u<v<h:
        raise ArithmeticError('New q tests do not lie strictly inside the old sample range')
    return dict(accepted=[t['sign'] for t in values]==[1,-1] and all(t['passes_fixed_angle_component_gate'] for t in values),
                points=values,exact_previous_width=str(h-g),exact_candidate_width=str(v-u),width_reduction=float((h-g)/(v-u)),
                plan_sha256=PLAN,scope='Four actual angular evaluations at two fixed proposed q values in one finite scalar bin. Exact sampled sign evidence only; no uniqueness, continuity, or continuum error inference.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('plan',type=Path);p.add_argument('records',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
