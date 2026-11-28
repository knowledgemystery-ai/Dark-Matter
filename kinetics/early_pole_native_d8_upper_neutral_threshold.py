"""Observed in-bin neutral occupations and forward/inverse angular attribution."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE
from early_pole_native_d8_planned_upper_real import context,reduce,digest
from early_pole_native_d8_upper_checkpoint_pack import unpack
from early_pole_native_d8_upper_signed_nodes import transition


def enclosure(xs):
    a,b=min(xs),max(xs)
    return dict(rational=[str(a),str(b)],decimal=[float(a),float(b)])


def metrics(records,held,both_donors=None):
    r=sorted(records)
    if len(r)<2 or any(a[0]>=b[0] for a,b in zip(r[:-1],r[1:],strict=True)):
        raise ArithmeticError('Expected an ordered finite in-bin sampled panel path')
    occ=r[0][1]
    if occ<=0 or any(x[1]!=occ for x in r):
        raise ArithmeticError('Cannot claim a fixed-bin decomposition with different native occupations')
    direct=[]; proxy=[]; ratio=[]; residual=[]; gaps=[]; swap=[]
    for _,f,X,Y,S,*_ in r:
        if min(X,Y,S)<=0:
            raise ArithmeticError('All angular occupation denominators must be strictly positive')
        direct.append(f*Y/(X+f*S))
        proxy.append(f/(1+(1+f)*S/Y))
        ratio.append(S/Y)
        residual.append(abs(direct[-1]/proxy[-1]-1))
        saturation=X/(X+f*S)
        if saturation!=1-direct[-1]*S/Y:
            raise ArithmeticError('Exact formal upper saturation identity did not reclose')
        gaps.append(saturation)
        if both_donors is not None:
            v0,v1=[h*Y/(X+h*S) for h in both_donors]
            swap.append(abs(v0/v1-1))
    q=[x[0] for x in r]
    exact_adjacent_secants=[(d1-d0)/(q1-q0) for d0,d1,q0,q1 in
                            zip(direct[:-1],direct[1:],q[:-1],q[1:],strict=True)]
    return dict(node_count=len(r),held_native_donor=str(occ),q_sample_endpoint_range=[float(q[0]),float(q[-1])],
                signed_number_thresholds=enclosure(direct),sampled_threshold_secants=enclosure(exact_adjacent_secants),
                angular_affine_over_inverse_bounds=enclosure(ratio),
                strictly_increasing_threshold_sample_steps=sum(t>0 for t in exact_adjacent_secants),
                strictly_decreasing_angular_ratio_sample_steps=sum(a>b for a,b in zip(ratio[:-1],ratio[1:],strict=True)),
                max_relative_threshold_closure_from_angular_ratio=float(max(residual)),
                relative_gap_to_formal_large_donor_limit=enclosure(gaps),
                relative_interchanging_fixed_donors_on_same_node_bounds=enclosure(swap) if swap else None),[
                    (float(x[0]),held-n,*x[5:]) for x,n in zip(r,direct,strict=True)]


def run(root,signed_nodes):
    u=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    r=json.loads(u)
    v=signed_nodes.read_bytes()
    z=json.loads(v)
    if z['upper_sha256']!=digest(u):
        raise ArithmeticError('The previously accepted full upper archive must match the signed-node comparator')
    held=F(z['held_n'])
    output=[]
    with TemporaryDirectory() as td:
        w=Path(td)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if reduce(root,w)!=r:
            raise ArithmeticError('Original exact receipt for both full upper meshes must reproduce before a threshold analysis')
        for m in (1,2):
            _,_,edges,f,_=context(root,m)
            bins={}
            for p in sorted((w/f'mesh{m}').glob('upper-*.json')):
                b=p.read_bytes()
                if digest(b)!=r['validated_node_file_sha256'][m-1][p.name]:
                    raise ArithmeticError('Original complete upper node custody changed')
                a=json.loads(b)['record']
                c=a['contract']
                j=int(address(edges,[c['bounds']])[0])
                bins.setdefault(j,[]).append((F(c['q']),F(f[j]),*map(F,a['angle']),c['panel'],j))
            if sorted(bins)!=[26,27]:
                raise ArithmeticError('Only the two matched original scalar bins are measured on this interval')
            rows=[]; signs=[]
            donors=sorted({t[1] for q in bins.values() for t in q})
            if len(donors)!=2:
                raise ArithmeticError('Need both exact frozen upper native occupation donors')
            for j,x in sorted(bins.items()):
                t,data=metrics(x,held,donors)
                signs.extend(data)
                rows.append(dict(finite_scalar_bin=j,**t))
            a=z['meshes'][m-1]
            if m!=a['mesh'] or transition(sorted(signs))!={k:a[k] for k in ('counts','adjacent_sample_sign_changes')}:
                raise ArithmeticError('Independent threshold comparison must exactly replay the signed nodes')
            output.append(dict(mesh=m,bins=rows,donor_max_over_min=float(donors[1]/donors[0])))
    return dict(scope='Observed sampled in-bin thresholds for the exact held D8 upper archives only. No inter-node continuity, derivative bounds, global pointwise monotonicity, angular or radial continuum error bounds.',
                by_mesh=output,held_reference_occupation=str(held),signed_node_comparator_sha256=digest(v),
                original_upper_sha256=digest(u),formula='n*=f*B/(F+f*S); when F=B+S this is f/(1+(1+f)*S/B).')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('signed_nodes',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
