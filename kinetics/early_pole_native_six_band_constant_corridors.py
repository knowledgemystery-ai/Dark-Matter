"""Compare complete [1,15] strict whole and per-band constant held sign controls."""
import argparse
from fractions import Fraction as F
import json
from hashlib import sha256
from pathlib import Path
from math import inf,nextafter

from early_pole_native_d8_all_bands_corridor import band_row, constrain
from early_pole_native_d8_full_held_corridor import CUTS, box, run as upper

LOW_Q=[1e-6,3e-6]
FULL='8a12a00603c8d68e2213d27d20e6aa5ba0e39f6e40aeeb431d41210949131708'
LOC='f91753662840efb08214aff85fccb2662f1b2be07915580ccaf43eb4fdcd093f'
LOW24='d7f771d8df8740e51411e357f057a012c8d7cebae4f76fece936b31b025ca12e'
LOW8='f740e009f83c3b3f1d8f95a8fcd9a6f7b883fb8e6826ab385ef94203977966db'
JOIN='0bc0e13498d51a399a2d2d81e35808a8f7a4b7b6f9cf747458d7291deb813000'


def read(p,want):
    b=p.read_bytes()
    if sha256(b).hexdigest()!=want:
        raise ArithmeticError('Use exact published provenance: '+p.name)
    return json.loads(b)


def inspection(B,D,k,m,q,n):
    a,z=n*D[0]-B[1],n*D[1]-B[0]
    if not 0<B[0]<=B[1] or not 0<D[0]<=D[1] or not (a>0 or z<0):
        raise ArithmeticError('Strict matched source signs at nominal occupation required')
    return dict(level=k,q=q,moment=m,held_sign=int(a>0)-int(z<0),
                neutrality_exact=list(map(str,(B[0]/D[1],B[1]/D[0]))),
                held_net_exact=list(map(str,(a,z))))


def bounds_from_stored(rows):
    return [(tuple(map(F,x['inverse_exact'])),tuple(map(F,x['slope_exact']))) for x in rows]


def compare(lower,expanded,aggregate,older_local,older_total,n):
    z=[]
    for nm in (1,3):
        pick=lambda rr:[r for r in rr if r['moment']<nm]
        a=constrain(pick(expanded),n); b=constrain(pick(aggregate),n)
        known_old_local=next(r for r in older_local if r['moment_count_up_to']==nm)
        old_total=next(r for r in older_total if r['moment_count_up_to']==nm)
        ll,lh=map(F,a['shared_open_occupation_exact'])
        wl,wh=map(F,b['shared_open_occupation_exact'])
        cl,ch=map(F,known_old_local['shared_open_occupation_exact'])
        tl,th=map(F,old_total['constant_open_occupation_exact'])
        if not (cl<=ll<n<lh<=ch and wl<=ll<lh<=wh):
            raise ArithmeticError('Each preserved finite band sign must imply its original integrated chart sign here')
        if not all(x['q']==LOW_Q for x in lower):
            raise ArithmeticError('Not the three exact new lower pieces')
        z.append(dict(moment_count_up_to=nm,local=a,whole=b,local_window_unchanged=(cl,ch)==(ll,lh),
            new_local_to_whole_width=float((lh-ll)/(wh-wl)),
            change_whole_endpoints_absolute=[float(wl-tl),float(wh-th)]))
    return z


def run(low24,low8,original_whole,original_local,completed,**kwargs):
    a=read(low24,LOW24); b=read(low8,LOW8); full=read(original_whole,FULL)
    local=read(original_local,LOC); joined=read(completed,JOIN)
    n=F(joined['held_n']); qs=[LOW_Q[0],*CUTS]
    if not (a['q']==b['q']==LOW_Q and joined['q']==[qs[0],qs[-1]]
            and joined['exact_shared_cut']==CUTS[0] and float(n)==a['same_held_occupation']
            ==b['same_held_occupation']==full['nominal_occupation']==local['nominal_occupation']):
        raise ArithmeticError('Exact joined lower apertures and identical occupancy required')
    c={}
    def sink(parts,n0):
        if n0!=n: raise ArithmeticError('Upper common occupation changed')
        c.update(parts)
    replay=upper(**kwargs,coefficient_sink=sink)
    if json.loads(json.dumps(replay,allow_nan=False))!=full:
        raise ArithmeticError('All original upper matched inputs must reclose')
    X=[*a['charts'],dict(level=b['level'],bands=b['bands'],panel_count=36)]
    low,wide,tot,counts=[],[],[],[]
    for k,nm,L,C,J in zip((2,4,8),(1,3,3),X,local['chart_band_boxes'],joined['by_level'],strict=True):
        p=c[k]; lo=bounds_from_stored(L['bands'])
        if not L['level']==C['level']==J['level']==k or len(lo)!=nm or J['moment_count']!=nm:
            raise ArithmeticError('D2 number only; no filling unsupported observations')
        for j,(B,D) in enumerate(lo):
            low.append(inspection(B,D,k,j,LOW_Q,n))
        wide.extend(low[-nm:])
        old=[band_row(box([r]),j,k,[r[0][0][0],r[0][-1][-1]],n) for r in p for j in range(nm)]
        if old!=C['observations']:
            raise ArithmeticError('No changes or omissions to earlier five local blocks')
        wide.extend(old)
        u=box(p)
        for j,(B,D) in enumerate(lo):
            ib=(B[0]+u[0,j,0],B[1]+u[1,j,0]); sl=(D[0]+u[0,j,1],D[1]+u[1,j,1])
            z=inspection(ib,sl,k,j,joined['q'],n)
            aur=J['observed'][j]; l,h=map(F,z['held_net_exact'])
            rr,ss=map(F,aur['exact_accumulated_inputs'])
            if z['held_sign']!=aur['strict_sign'] or max(l,rr)>min(h,ss):
                raise ArithmeticError('Independent enclosing integrated margins must overlap')
            tot.append(z)
        counts.append(dict(level=k,exact_panels_per_band=[L['panel_count'],*[len(r[0]) for r in p]]))
    g=compare(low,wide,tot,local['common_constant_windows'],full['constant_windows'],n)
    return dict(scope='Exact rational finite observed boxes at one held constant per run; not physical or spatial-limit rates.',
                q_band_edges=qs,nominal=float(n),panels=counts,added_lower_signed_rows=low,admitted_all_local_rows=wide,
                admitted_integrated_rows=tot,windows=g,exact_source_sha256=[LOW24,LOW8,FULL,LOC,JOIN])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('low24','low8','original_whole','original_local','completed',
                'root','below','highroot','middle','middle_core','eight','high','canary','reference','prior_affine'):
        p.add_argument(key,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
