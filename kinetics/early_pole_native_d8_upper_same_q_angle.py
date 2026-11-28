"""Fixed-q angular refinement only, on the two archived sign-reversal abscissas."""
import argparse
import fcntl
from fractions import Fraction as F
import json
import numpy as np
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE,K,angle,transverse_real_pauli
from early_pole_native_d8_planned_upper_real import context,reduce,digest,wire
from early_pole_native_d8_upper_checkpoint_pack import unpack

SIGNED_SHA='72cabde0e31582f42f82e5ba1bf91b3661c389df11ae1f6a7ecd85c08c3f8e5f'
DONOR_SHA='631a5ea2c17b1d381c9db0af51a509a2d6237cfed9fddc9bec2e3cc0376258ec'
ANGLE=[14,22,36]
EXPECTED_PANEL=176


def freeze(root,signed,donor):
    p=signed.read_bytes()
    r=donor.read_bytes()
    A=json.loads(p); D=json.loads(r)
    if [digest(p),digest(r)]!=[SIGNED_SHA,DONOR_SHA] or D['signed_node_comparator_sha256']!=SIGNED_SHA:
        raise ArithmeticError('Only the previously completed and published sign/donor receipts may define this test')
    h=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    old=json.loads(h)
    if A['upper_sha256']!=digest(h):
        raise ArithmeticError('Original complete accepted D8 archives required')
    with TemporaryDirectory() as td:
        w=Path(td)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if reduce(root,w)!=old:
            raise ArithmeticError('Do not adopt a partial original kernel chart')
        M,_,bins,f,c=context(root,2)
        e=A['meshes'][1]['adjacent_sample_sign_changes']
        if len(e)!=1 or e[0]['panels']!=[EXPECTED_PANEL]*2 or e[0]['signs']!=[1,-1] or e[0]['finite_scalar_bins']!=[26,26]:
            raise ArithmeticError('Only the two exact original fine abscissas in bin 26 are prespecified')
        want=[e[0]['left'],e[0]['right']]
        chosen={}
        for p in sorted((w/'mesh2').glob(f'upper-{EXPECTED_PANEL:03d}-*.json')):
            b=p.read_bytes()
            if digest(b)!=old['validated_node_file_sha256'][1][p.name]:
                raise ArithmeticError('Original fine references cannot be replaced')
            a=json.loads(b)['record']; s=a['contract']
            if s['q'] in want:
                j=int(address(bins,[s['bounds']])[0])
                if j!=26: raise ArithmeticError('Node paired in different scalar histogram')
                chosen[s['q']]=(a, f[j], digest(b))
        if sorted(chosen)!=want:
            raise ArithmeticError('Both original fine reversal abscissas must be available')
    names=(Path(__file__),Path(angle.__code__.co_filename),Path(transverse_real_pauli.__code__.co_filename))
    files={p.name:digest(p.read_bytes()) for p in names}
    n=F(A['held_n'])
    return M,c,n,[dict(node=q,scale_state=DONOR_SHA,original_signed=SIGNED_SHA,
                       exact_upper_accepted=digest(h),side=side,prior_angular_mesh=M['mesh'][1:],
                       refined_angular_mesh=ANGLE,prior_angle=chosen[q][0]['angle'],prior_exact_node_sha256=chosen[q][2],
                       positive_native_donor=float(chosen[q][1]),sources=files) for q,side in zip(want,('left','right'),strict=True)]


def result(angles,d):
    if len(angles)!=3:
        raise ArithmeticError('Exact positive forward, inverse and affine terms required')
    a,b,s=map(F,angles)
    if min(a,b,s)<=0 or abs((b+s)/a-1)>F('7e-13'):
        raise ArithmeticError('Angular affine closure failed at one fully matched q')
    return d*b/(a+d*s)


def at(root,tmp,side,M,c,ref,compute):
    tmp.mkdir(parents=True,exist_ok=True)
    with (tmp/f'{side}.lock').open('a+b') as l:
        fcntl.flock(l.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=tmp/f'{side}.json'
        if not p.exists():
            if not compute: raise FileNotFoundError(p)
            q=ref['node']
            z=angle(c['charges'],K,M['omega'],M['residue'],np.hypot(q,M['scalar_mass']),'T',ANGLE[0],tuple(ANGLE[1:]),
                    q,occupation_callbacks=c['callbacks'],mirror_azimuth=True,
                    transverse_vertex_kernel=transverse_real_pauli)[0].tolist()
            body=dict(contract=ref,refined_angle=z)
            box=dict(record=body,sha256=digest(wire(body)))
            y=p.with_suffix('.tmp')
            y.write_bytes(wire(box)+b'\n')
            y.replace(p)
        b=p.read_bytes()
        z=json.loads(b)
        if z['record']['contract']!=ref or z['sha256']!=digest(wire(z['record'])):
            raise ArithmeticError('Exact same-q refinement node does not match its frozen reference')
        return z['record']['refined_angle'],digest(b)


def finish_one(ref,z,n,archive_hash):
    native=F(ref['positive_native_donor'])
    source=ref['prior_angle']
    a,b=[result(k,native) for k in (source,z)]
    max_drift=max(abs(F(u)/F(v)-1) for u,v in zip(source,z,strict=True))
    raw=[(F(v[0])+native*F(v[2]),native*F(v[1])) for v in (source,z)]
    lo=n*min(x for x,y in raw)-max(y for x,y in raw)
    hi=n*max(x for x,y in raw)-min(y for x,y in raw)
    sg=int(lo>0)-int(hi<0)
    return dict(side=ref['side'],q=ref['node'],complete_archive_sha256=archive_hash,
                observed_thresholds_original_refined=[float(a),float(b)],
                gross_max_relative_angle_drift=float(max_drift),exact_conservative_signed_panel_factor=[str(lo),str(hi)],
                signed_factor_display=[float(lo),float(hi)],sign=sg,passes_fixed_angle_component_gate=max_drift<=F('6e-5'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','signed','donor','scratch'):
        p.add_argument(name,type=Path)
    p.add_argument('mode',choices=('plan','left','right','finish'))
    a=p.parse_args()
    M,c,n,v=freeze(a.root,a.signed,a.donor)
    if a.mode=='plan':
        print(json.dumps(v,indent=2,allow_nan=False))
    elif a.mode=='finish':
        items=[]
        for z in v:
            coefficients,h=at(a.root,a.scratch,z['side'],M,c,z,False)
            items.append(finish_one(z,coefficients,n,h))
        ok=[z['sign'] for z in items]==[1,-1] and all(z['passes_fixed_angle_component_gate'] for z in items)
        print(json.dumps(dict(accepted=ok,angular_order=ANGLE,observed=items,
                              scope='Visited only two originally sampled q values, with separately refined angular quadrature. Not a continuum error bound or inference about an unsampled q.'),indent=2))
    else:
        ref=next(z for z in v if z['side']==a.mode)
        terms,h=at(a.root,a.scratch,a.mode,M,c,ref,True)
        print(json.dumps(finish_one(ref,terms,n,h),indent=2,allow_nan=False))
