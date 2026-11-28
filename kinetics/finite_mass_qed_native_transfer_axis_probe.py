"""Two fixed-q local probes for the causes of the native transfer mesh drift."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load, pole

PLAN = (
    ('coarse', 4, 5, 12, True),
    ('medium_stock', 8, 8, 18, False),
    ('medium_mirror', 8, 8, 18, True),
    ('cosine_only', 12, 8, 18, True),
    ('energy_only', 8, 12, 18, True),
    ('azimuth_only', 8, 8, 24, True),
    ('all_refined', 12, 12, 24, True),
)
EXPECTED = {2: [0.0016314750444362837, 0.0017038809443140233],
            227: [0.0034139504806878027, 0.0035792827463985797]}


def setup(root, panel):
    d, ch, _ = load('fine')
    m=d['checkpoints'][-1]['scalar_pole_over_T']
    k=.0015
    w,R=pole(ch,'T',k)
    anchors=[root/f'fine-transfer-bridge-{i}.jsonl.gz' for i in (0,1)]
    groups=[read(p) for p in anchors]
    if any(len(g)!=234 or any(x['panel']!=i or x['omega']!=w or x['k']!=k
                             for i,x in enumerate(g)) for g in groups):
        raise ArithmeticError('Both complete original fine bridge files must match the held pole')
    l=min(i for i,x in enumerate(groups[0]) if np.hypot(m,x['limits'][0])>=w)
    if l!=154:
        raise ArithmeticError('Original crossing moved')
    indices=range(0,154) if panel==2 else range(154,234)
    a,b=groups
    def gross_inverse_difference(i):
        z=np.subtract(b[i]['number_scalar_energy_and_centered_coefficients'],
                      a[i]['number_scalar_energy_and_centered_coefficients'])
        return abs((w-m)*z[0,1]-z[2,1])
    actual=max(indices,key=gross_inverse_difference)
    if actual!=panel or a[panel]['limits']!=EXPECTED[panel] or b[panel]['limits']!=EXPECTED[panel]:
        raise ArithmeticError('Require exact maximum absolute charged inverse panel on the sign side')
    q=sum(EXPECTED[panel])/2.
    E=np.hypot(m,q)
    sign=int(np.sign(E-w))
    if sign!=(-1 if panel==2 else 1):
        raise ArithmeticError('Fixed q must remain on its declared transfer side')
    meta=dict(panel=panel,limits=EXPECTED[panel],q=q,k=k,omega=w,mass=m,residue=R,
              transfer_sign=sign,archive_sha256=[hashlib.sha256(p.read_bytes()).hexdigest() for p in anchors],
              scope='A single exact midpoint per sign. No q quadrature, integrated rate, or error bound.')
    return meta,ch,E


def row(root,panel,i):
    x,ch,E=setup(root,panel)
    label,u,v,a,mirror=PLAN[i]
    C,N,L,D=angle(ch,x['k'],x['omega'],x['residue'],E,'T',u,(v,a),x['q'],
                  allow_future_spacelike=True,mirror_azimuth=mirror)
    if (not np.isfinite(C).all() or min(C[:2])<=0 or
        abs(C[0]-C[1]-C[2])/max(C[:2])>5e-13):
        raise ArithmeticError('Two nonzero gross coefficients and closure required')
    return dict(x,config=label,orders=[u,v,a],mirror=mirror,
                coefficients=C.tolist(),support_counts=N.tolist(),angular_panels=L,angular_defect=D)


def analyze(sets):
    out=[]
    for rows in sets:
        if [x['config'] for x in rows]!=[x[0] for x in PLAN]:
            raise ArithmeticError('All frozen local probe meshes required')
        orig=rows[1]
        for i,x in enumerate(rows):
            if (any(x[k]!=orig[k] for k in ('q','panel','limits','archive_sha256','transfer_sign',
                                           'mass','k','omega','residue','angular_panels')) or
                x['orders']!=list(PLAN[i][1:4]) or x['mirror']!=PLAN[i][-1]):
                raise ArithmeticError('Frozen q, topology, or rule changed')
        A,B=[np.asarray(rows[i]['coefficients']) for i in (1,2)]
        parity=float(np.max(abs(B-A))/max(A[:2]))
        if parity>2e-12 or rows[1]['support_counts']!=rows[2]['support_counts']:
            raise ArithmeticError('Reflected local quadrature fails stock control')
        rel=lambda v:((np.asarray(v['coefficients'])-B)/np.r_[B[:2],max(B[:2])])
        axes=np.array([rel(r) for r in rows[3:6]])
        together=rel(rows[-1])
        out.append(dict(panel=orig['panel'],q=orig['q'],transfer_sign=orig['transfer_sign'],
                        max_stock_mirror_difference=parity,coarse_vs_medium=rel(rows[0]).tolist(),
                        axis_order=['cosine','radial_energy','azimuth'],by_single_axis=axes.tolist(),
                        jointly_refined=together.tolist(),nonadditivity=(together-axes.sum(axis=0)).tolist(),
                        largest_local_inverse_axis=['cosine','radial_energy','azimuth'][np.argmax(abs(axes[:,1]))]))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('panel',type=int,choices=tuple(EXPECTED))
    p.add_argument('rule',type=int,choices=range(len(PLAN)))
    a=p.parse_args()
    print(json.dumps(row(a.root,a.panel,a.rule),indent=2,allow_nan=False))
