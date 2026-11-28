"""Cross-check an apparent upper D8 sign reversal on existing quadrature nodes."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE
from early_pole_native_d8_planned_upper_real import context,reduce,digest
from early_pole_native_d8_upper_checkpoint_pack import unpack


def transition(samples):
    q=[x[0] for x in samples]
    if len(q)<2 or any(a>=b for a,b in zip(q[:-1],q[1:],strict=True)):
        raise ArithmeticError('Strict ordered archived abscissas required')
    tags=[int(z>0)-int(z<0) for _,z,*_ in samples]
    changes=[]
    for j,(a,b) in enumerate(zip(tags[:-1],tags[1:],strict=True)):
        if a!=b:
            changes.append(dict(left=samples[j][0],right=samples[j+1][0],signs=[a,b],
                                panels=[samples[j][2],samples[j+1][2]],
                                finite_scalar_bins=[samples[j][3],samples[j+1][3]]))
    return dict(counts=[tags.count(s) for s in (-1,0,1)],adjacent_sample_sign_changes=changes)


def run(root):
    p=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
    r=json.loads(p)
    n=F(json.loads((root/f'early-pole-native-d8-disjoint-held-signs-{DATE}.json').read_bytes())['held_occupation'])
    forms=[]
    with TemporaryDirectory() as t:
        w=Path(t)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if reduce(root,w)!=r:
            raise ArithmeticError('All original upper archives and published gate must reproduce for both meshes')
        for m in (1,2):
            M,e,sc,f,_=context(root,m)
            a=[]
            direct=F(0)
            for z in sorted((w/f'mesh{m}').glob('upper-*.json')):
                b=z.read_bytes()
                if digest(b)!=r['validated_node_file_sha256'][m-1][z.name]:
                    raise ArithmeticError('Strict original retained node receipt required')
                rec=json.loads(b)['record']
                c=rec['contract']
                j=c['panel']; q=c['q']
                I=int(address(sc,[c['bounds']])[0])
                x,y,s=map(F,rec['angle']); f0=F(f[I])
                value=n*(x+f0*s)-f0*y
                a.append((q,value,j,I))
                direct+=F(c['weight'])*F(q)*F(q)*value/F(float(np.hypot(q,M['scalar_mass'])))
            official=r['by_mesh_weighted_totals'][m-1][0]
            tol=abs(direct/(n*F(official[2])-F(official[1]))-1)
            if tol>F('3e-10'):
                raise ArithmeticError('Ratios must reclose the published signed weighted number on each complete mesh')
            forms.append(dict(mesh=m,observed_number_sum=float(direct),
                              relative_reclosure=float(tol),**transition(sorted(a))))
    return dict(scope='Existing discrete D8 upper q quadrature nodes and their approximate angular integrals only. No association or interpolation between radial meshes, no proven pointwise continuum zero or suppression of a different chart.',
                held_n=float(n),upper_sha256=digest(p),meshes=forms)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
