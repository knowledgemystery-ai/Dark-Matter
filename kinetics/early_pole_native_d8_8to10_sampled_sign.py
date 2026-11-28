"""Exact finite signed number structure on the admitted D8 8–10 node archive."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import address
from early_pole_native_d8_8to10_weighted_run import context,finish
from early_pole_native_d8_upper_signed_nodes import transition


def ordered_signed(root,scratch,core,m):
    (meta,edges,bins,f,kernel),plan=context(root,m)
    n=F(core['n'])
    with_sign=[]
    net=[]
    for j in plan['exact_clipped_panel_ids']:
        signed=F(0)
        for i in range(meta['mesh'][0]):
            name=f'upper-{j:03d}-{i:02d}.json'
            raw=(scratch/f'mesh{m}'/name).read_bytes()
            if sha256(raw).hexdigest()!=core['node_file_sha256'][m-1][name]:
                raise ArithmeticError('All original whole certified node records must be byte-identical')
            t=json.loads(raw)['record']
            p=t['contract']
            b=int(address(bins,[edges[j:j+2]])[0])
            f0=F(f[b])
            a,y,d=map(F,t['angle'])
            x=n*(a+f0*d)-f0*y
            q=p['q']
            signed+=F(p['weight'])*F(q)**2*x/F(float(np.hypot(q,meta['scalar_mass'])))
            with_sign.append((q,x,j,b))
        net.append(signed)
    node=transition(sorted(with_sign))
    E=sum(net)
    O=core['weighted_moments_both_D8_meshes'][m-1][0]
    old=n*F(O[2])-F(O[1])
    norm=max(abs(E),abs(old),sum(map(abs,net))/100000000)
    if not norm or abs(E-old)/norm>F('6e-10'):
        raise ArithmeticError('Independent weighted whole-aperture net must reclose exactly in the observed gate')
    groups=[]
    for i,z in enumerate(net):
        t=int(z>0)-int(z<0)
        if groups and groups[-1]['sign']==t:
            groups[-1]['endpoint_panel_id_high']=plan['exact_clipped_panel_ids'][i]
        else:
            groups.append(dict(sign=t,endpoint_panel_id_low=plan['exact_clipped_panel_ids'][i],
                               endpoint_panel_id_high=plan['exact_clipped_panel_ids'][i]))
    return dict(mesh=m,observed_signed_sum=float(E),signed_mesh_reclosure_relative=float(abs(old-E)/norm),
                sampled_number_factors=node,whole_panel_sign_groups=groups,
                gross_absolute_panel_net_over_absolute_total=(float(sum(map(abs,net))/abs(E)) if E else None))


def run(root,scratch,accepted):
    raw=accepted.read_bytes()
    a=json.loads(raw)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=a:
        raise ArithmeticError('Both complete original 8–10 chart ledgers must replay first')
    return dict(accepted_input_sha256=sha256(raw).hexdigest(),aperture=a['q'],held_n=a['n'],
                nodes=[ordered_signed(root,scratch,a,k) for k in (1,2)],
                scope='Archived D8 8–10 weighted only, two exact finite mesh sample paths. No assertion about the continuum or unsampled gaps.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','scratch','accepted'):p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
