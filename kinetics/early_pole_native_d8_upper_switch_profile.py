"""Exact sampled switch sensitivity with fixed archived angular kernels."""
import argparse
from fractions import Fraction as F
import json
from math import hypot
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE
from early_pole_native_d8_planned_upper_real import context,reduce,digest
from early_pole_native_d8_upper_checkpoint_pack import unpack

SIGNED_SHA='72cabde0e31582f42f82e5ba1bf91b3661c389df11ae1f6a7ecd85c08c3f8e5f'
KNOTS=[(F(q),F(v)) for q,v in [(1.2187162771792214e-5,0),(1.2217162771792213e-5,-1),
       (1.2228939785131198e-5,-1),(1.2256539426087134e-5,1),(1.2268316439426119e-5,1),
       (1.2298316439426118e-5,0)]]
TUBE=F(1,1000)
SAFE_UPWARD_SECANT=F('6.87e-5')


def profile(q):
    for (a,u),(b,v) in zip(KNOTS[:-1],KNOTS[1:],strict=True):
        if a<=q<=b:
            t=(q-a)/(b-a)
            return TUBE*(u+(v-u)*t*t*(3-2*t))
    return F(0)


def bits(series):
    s=[int(a>0)-int(a<0) for a in series]
    return dict(counts=[s.count(i) for i in (-1,0,1)],changes=[i for (i,(a,b)) in enumerate(
                     zip(s[:-1],s[1:],strict=True)) if a!=b])


def analyze(A,n,profile_fn=profile):
    q,T,W=map(list,zip(*sorted(A),strict=True))
    if min(W)<=0 or any(a>=b or c>=d for a,b,c,d in zip(q[:-1],q[1:],T[:-1],T[1:],strict=True)):
        raise ArithmeticError('Expected strictly ordered original observed threshold and positive kernels')
    rough=[n-t for t in T]
    tag=bits(rough)
    if len(tag['changes'])!=1 or n<=T[0] or n>=T[-1]:
        raise ArithmeticError('Uniform profile must exactly replay the one original reversal')
    alone=min(abs(1-t/n) for t in T)
    L=[max(0,1-a/n) for a in T]
    R=[max(0,a/n-1) for a in T]
    amp,i,j=min((max(L[i],R[j]),i,j) for i in range(len(T)) for j in range(i+1,len(T)))
    d=[profile_fn(q0) for q0 in q]
    sw=bits([n*(1+x)-t for x,t in zip(d,T,strict=True)])
    if max(map(abs,d))>TUBE or len(sw['changes'])!=3:
        raise ArithmeticError('The common bounded smooth sample counterexample did not replay')
    sigma=sum(w*(n-t) for w,t in zip(W,T,strict=True))
    nu=sum(w*(n*(1+x)-t) for w,x,t in zip(W,d,T,strict=True))
    delta=-sigma/(n*sum(W))
    slope=min((b-a)/(y-x) for a,b,x,y in zip(T[:-1],T[1:],q[:-1],q[1:],strict=True))
    if not (0<amp<TUBE<delta and sigma<0 and nu<0 and slope>SAFE_UPWARD_SECANT and
                n*F('0.98')>T[0] and n*F('1.02')<T[-1]):
        raise ArithmeticError('Finite shape and aggregate signs or one-switch condition did not close')
    return dict(original=tag,common_smooth_witness=sw,first_single_sign_infimum=str(alone),reverse_pair_infimum=str(amp),
                reverse_pair_q=list(map(float,[q[i],q[j]])),old_net=float(sigma),smooth_witness_net=float(nu),
                total_loss_strict_arbitrary_node_radius=str(delta),total_loss_radius_display=float(delta),
                smallest_exact_threshold_secant=str(slope),smallest_threshold_secant_display=float(slope))


def run(root,signed,profile_fn=profile):
    a=signed.read_bytes()
    if digest(a)!=SIGNED_SHA:
        raise ArithmeticError('Require the originally published complete sign receipt')
    z=json.loads(a); n=F(z['held_n'])
    b=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    r=json.loads(b)
    if z['upper_sha256']!=digest(b):
        raise ArithmeticError('Original full accepted aperture required')
    out=[]
    with TemporaryDirectory() as td:
        w=Path(td)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if reduce(root,w)!=r:
            raise ArithmeticError('Original two complete meshes must pass their previous numerical gate')
        for m in (1,2):
            C,_,edges,f,_=context(root,m)
            rows=[]
            for p in sorted((w/f'mesh{m}').glob('upper-*.json')):
                b=p.read_bytes()
                if digest(b)!=r['validated_node_file_sha256'][m-1][p.name]:
                    raise ArithmeticError('Require unchanged original node bytes')
                y=json.loads(b)['record']; c=y['contract']
                a,d,s=map(F,y['angle']); h=F(f[address(edges,[c['bounds']])[0]])
                q=F(c['q']); W=F(c['weight'])*q*q*(a+h*s)/F(hypot(c['q'],C['scalar_mass']))
                rows.append((q,h*d/(a+h*s),W))
            x=analyze(rows,n,profile_fn)
            z0=z['meshes'][m-1]
            if x['original']['counts']!=z0['counts'] or abs(x['old_net']/z0['observed_number_sum']-1)>4e-13:
                raise ArithmeticError('Independent algebra must close the original archived signed number')
            out.append(dict(mesh=m,**x))
    return dict(scope='Exact algebra on originally saved sampled D8 upper nodes only, common arbitrary held n(q) changes the response weight without recomputing any kernel. No inference about a physical profile or continuum root.',
                envelope_amplitude=str(TUBE),smooth_piecewise_cubic_knots=[[str(x),str(y)] for x,y in KNOTS],
                strict_single_switch_sufficient_upward_nodal_secant=str(SAFE_UPWARD_SECANT),
                single_switch_sufficient_amplitude_tube='1/50',
                sampled_meshes=out,signed_reference_sha256=SIGNED_SHA)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('signed',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
