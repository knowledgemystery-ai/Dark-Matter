"""Exact donor intervals sustaining the observed finite held D8 number signs."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE
from early_pole_native_d8_planned_upper_real import context,reduce,digest,wire
from early_pole_native_d8_upper_checkpoint_pack import unpack

SIGN_SHA='72cabde0e31582f42f82e5ba1bf91b3661c389df11ae1f6a7ecd85c08c3f8e5f'
PAIR_SHA='df37d0b723da9cefb2b1426895f615b3601df6e27de6ef666dc7cabea1ac6e8c'


def sign(v):
    return int(v>0)-int(v<0)


def cutoff(terms,n):
    A,B,S=map(F,terms)
    if min(A,B,S,n)<=0 or abs((B+S)/A-1)>F('7e-13'):
        raise ArithmeticError('Positive affine angular samples required')
    gap=B-n*S
    if gap<=0:
        return None
    x=n*A/gap
    if n*A+x*(n*S-B)!=0:
        raise ArithmeticError('An isolated denominator must reclose its exact root')
    return x


def summarize(ledger):
    losing=[v for v in ledger if v['sg']==-1]
    n=len(ledger)
    if any(v['sg']!=1 for v in ledger if v['cut'] is None) or any(v['cut'] is None for v in losing):
        raise ArithmeticError('Invalid all-donor sign identity on an exact archived input')
    x=min(losing,key=lambda r:r['cut'])
    y=max(losing,key=lambda r:r['cut'])
    Q=[]
    for v in (x,y):
        Q.append(dict(q=v['q'],panel=v['panel'],finite_scalar_bin=v['bin'],
                      cutoff_exact=str(v['cut']),cutoff_display=float(v['cut']),
                      exact_native_over_cutoff=str(v['native']/v['cut'])))
    return dict(node_count=n,all_nonnegative_donor_gain_count=sum(v['cut'] is None for v in ledger),
                nominal_loss_count=len(losing),conditional_gain_count=sum(v['cut'] is not None and v['sg']==1 for v in ledger),
                negative_node_donor_cutoff_extrema=Q)


def run(root,signed,paired,refined):
    a=signed.read_bytes(); d=paired.read_bytes()
    if [digest(a),digest(d)]!=[SIGN_SHA,PAIR_SHA]:
        raise ArithmeticError('Exact prior signed comparison and same-q angular fixture required')
    A,D=json.loads(a),json.loads(d)
    if not D['accepted']:
        raise ArithmeticError('Require both exact higher angular-order signs')
    b=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    B=json.loads(b)
    if A['upper_sha256']!=digest(b):
        raise ArithmeticError('Original whole signed aperture required')
    n=F(A['held_n'])
    out=[]
    with TemporaryDirectory() as t:
        w=Path(t)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if reduce(root,w)!=B:
            raise ArithmeticError('Original paired upper signed input must exactly replay')
        for m in (1,2):
            _,_,edges,h,_=context(root,m)
            keep=[]
            for f in sorted((w/f'mesh{m}').glob('upper-*.json')):
                g=f.read_bytes()
                if digest(g)!=B['validated_node_file_sha256'][m-1][f.name]:
                    raise ArithmeticError('Original exact archived upper coefficient hashes required')
                r=json.loads(g)['record']; c=r['contract']
                i=int(address(edges,[c['bounds']])[0])
                native=F(h[i])
                A0,B0,S0=map(F,r['angle'])
                signed_value=n*A0+native*(n*S0-B0)
                x=cutoff(r['angle'],n)
                sg=sign(signed_value)
                if sg!= (1 if x is None else sign(x-native)):
                    raise ArithmeticError('Finite donor half-line must reclose every exact nominal node sign')
                keep.append(dict(q=c['q'],panel=c['panel'],bin=i,native=native,sg=sg,cut=x))
            q=summarize(keep)
            want=A['meshes'][m-1]['counts']
            if want!=[q['nominal_loss_count'],0,q['all_nonnegative_donor_gain_count']+q['conditional_gain_count']]:
                raise ArithmeticError('Every original sign count must reproduce')
            out.append(dict(mesh=m,**q))
    exact=[]
    for p in D['observed']:
        v=(refined/f"{p['side']}.json").read_bytes()
        f=json.loads(v)
        if digest(v)!=p['complete_archive_sha256'] or f['sha256']!=digest(wire(f['record'])):
            raise ArithmeticError('Exact new refined angular result bytes required')
        c=f['record']['contract']; ray=f['record']['refined_angle']; source=c['prior_angle']
        if c['node']!=p['q']:
            raise ArithmeticError('Recorded angular fixtures must have the same q')
        z=[cutoff(k,n) for k in (source,ray)]
        exact.append(dict(side=p['side'],q=p['q'],all_nonnegative_donor_gain=all(t is None for t in z),
                          exact_original_refined_donor_cutoffs=[str(t) if t is not None else None for t in z],
                          original_refined_cutoff_display=[float(t) if t is not None else None for t in z]))
    return dict(scope='Change one explicit held donor factor while keeping each exact sampled angular kernel and target occupation fixed. No redistribution, recomputed bath, bin-edge or unsampled continuum conclusion.',
                held_target=str(n),existing_meshes=out,refined_same_q=exact,
                paired_same_q_sha256=PAIR_SHA,original_signed_sha256=SIGN_SHA)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','signed','paired','refined'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
