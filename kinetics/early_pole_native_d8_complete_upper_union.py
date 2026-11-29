"""Join only the three now nonoverlapping exact paired weighted upper blocks."""
import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

LEVELS=(2,4,8)
UPPER_SHA='c50b451b64c868eb6872d5e48f85271186982dbc7db27560cf79d044cb20e472'
OLDER_GAP_SHA='1c0088a431984f709778eee6e17e7646ad61a77eae77fe5c4e9ec91a7f301287'
LOWER_JOIN_SHA='42bd6214d346c40ae2a2643a8b366658d5e5dad2d6464824f4bd2639ee59ace1'
NEW_GAP_SHA='70a30cfd353cf221886cc1201e7089b15c3dc0d5869471e3d6fc081e6a6e0b7b'
EXPECTED=[3e-6,1e-5,1.0689130895889085e-5,1.5e-5]


def sum_ranges(*boxes):
    if any(len(p)!=2 or F(p[0])>F(p[1]) for p in boxes):
        raise ArithmeticError('Every observed enclosure must have ordered bounds')
    a=sum(F(p[0]) for p in boxes)
    b=sum(F(p[1]) for p in boxes)
    return dict(observed_held_box=[nextafter(float(a),-inf),nextafter(float(b),inf)],
                exact_accumulated_inputs=[str(a),str(b)],strict_sign=int(a>0)-int(b<0))


def check_spans(lower,old,new,top):
    A=lower['contiguous_union']; B=old['aperture']; C=new['q']
    U=[p for p in top['paths'] if p['q'][0]==B[-1]]
    if not (A==EXPECTED[:2] and B==C==EXPECTED[1:3] and len(U)==3
       and all(v['q']==EXPECTED[2:] for v in U)
       and list(sorted(v['level'] for v in U))==list(LEVELS)):
        raise ArithmeticError('Matched exact [3,10], final-gap and older upper cover must join without overlaps or holes')
    return {k:next(v for v in U if v['level']==k) for k in LEVELS}


def run(lower,older_gap,new_gap,upper):
    paths=(lower,older_gap,new_gap,upper)
    data=[p.read_bytes() for p in paths]
    if data[3][:2]==b'\x1f\x8b':
        data[3]=gzip.decompress(data[3])
    h=[sha256(b).hexdigest() for b in data]
    if h!=[LOWER_JOIN_SHA,OLDER_GAP_SHA,NEW_GAP_SHA,UPPER_SHA]:
        raise ArithmeticError('Use the four exact immutable weighted ledgers')
    lower,old,new,top=map(json.loads,data)
    T=check_spans(lower,old,new,top)
    n=lower['fixed_occupation']
    if new['n']!=n or top['held_n']!=n or any(t['held_occupation']!=n for t in old['charts']):
        raise ArithmeticError('Every replayed finite block must use identical held target occupation')
    if (new['exact_native_panel_ids']!=list(range(149,157)) or
        max(new['weighted_and_raw_max_observed_paired_drifts'])>6e-5
        or list(map(len,new['node_file_sha256']))!=[32,64]):
        raise ArithmeticError('Need the two full exact last-gap meshes with their unchanged gates')
    out=[]
    for k,l in zip(LEVELS,lower['levels'],strict=True):
        if l['level']!=k:
            raise ArithmeticError('Exact levels mismatch')
        x=l['contiguous_3to10_net_boxes']
        if k in (2,4):
            (g,)=tuple(t for t in old['charts'] if t['level']==k)
            y=[t['observed_held_net'] for t in g['weighted_held_per_moment']]
        else:
            y=[m['exact_observed_bounds'] for m in new['held_weighted_observed_net_bound_by_moment']]
        z=[t['summed_exact_rational_bounds'] for t in T[k]['observed_moments']]
        if len(y)!=3 or len(z)!=3 or len(x)!=(1 if k==2 else 3):
            raise ArithmeticError('Do not infer any D2 signed energy from a number-only accepted lower comparison')
        out.append(dict(level=k,moment_count=len(x),
                        joined=[sum_ranges(a,b,c) for a,b,c in zip(x,y[:len(x)],z[:len(x)],strict=True)]))
    return dict(scope='Joined finite paired weighted ledgers at the chosen held n in one matched q support only. No below-3 support, larger q, continuum convergence, or changed kernels.',
                exact_joined_q=[EXPECTED[0],EXPECTED[-1]],adjacent_support_boundaries=EXPECTED,
                common_held_n=n,by_level=out,exact_input_sha256=h)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for q in ('lower','older_gap','new_gap','upper'):
        p.add_argument(q,type=Path)
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
