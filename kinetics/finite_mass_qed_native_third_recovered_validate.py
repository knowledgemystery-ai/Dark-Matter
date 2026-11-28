"""Validate exact outputs of the distinct recovered N34 route, separately from any legacy row."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import fsum
from pathlib import Path
import tarfile

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_third_recovered_route import ARCHIVE, BRANCH, OLD_WORKER, proof, as_json, work

COUNT=336
CUT=223
GATE=3e-5
SAMPLE=(3,329)


def h(b):return sha256(b).hexdigest()


def expected_name(order,i):return f'recovered-third-candidate-{order}-{i:03d}.json'


def records(p,order,ids):
    n=[expected_name(order,i) for i in ids]
    if p.is_dir():
        found=sorted(z.name for z in p.glob(f'recovered-third-candidate-{order}-*.json'))
        if found!=n:raise ArithmeticError('Exact complete selected scope required')
        return [(f,(p/f).read_bytes()) for f in n]
    with tarfile.open(p,'r:gz') as t:
        z=t.getmembers()
        if [x.name for x in z]!=n or any(not v.isfile() or v.size>65536 for v in z):
            raise ArithmeticError('Wrong exact tar member list or member type')
        return [(x.name,t.extractfile(x).read()) for x in z]


def pack(source,destination,order,sample=False):
    ids=SAMPLE if sample else range(COUNT)
    exact=records(source,order,ids)
    buf=BytesIO()
    with tarfile.open(fileobj=buf,mode='w',format=tarfile.USTAR_FORMAT) as t:
        for name,raw in exact:
            q=tarfile.TarInfo(name);q.size=len(raw);q.mode=0o644;q.mtime=0
            t.addfile(q,BytesIO(raw))
    b=gzip.compress(buf.getvalue(),compresslevel=9,mtime=0)
    with destination.open('xb') as f:f.write(b)
    if records(destination,order,ids)!=exact:raise ArithmeticError('Do not accept nonexact archive')
    return dict(order=order,count=len(exact),sha256=h(b),sample=sample)


def verify(raw,order,i,limits,t,p_digest,worker_digest):
    n,b=raw
    a=t['legacy_recipe'];m=a['scalar_mass'];w=a['omega']
    sign=-1 if i<CUT else 1
    meta=dict(panel=i,grid='third',limits=limits[i],outer_rule=a['observed_outer_meshes'][order-1],effective_azimuth=34,
              branch=BRANCH,sign_of_scalar_transfer=sign,legacy_admission_sha256=t['legacy_admission_sha256'],
              recovered_admission_sha256=p_digest,immutable_evaluator_sha256=OLD_WORKER,
              recovery_worker_sha256=worker_digest,fine_source_sha256=a['independent_fine_certificate_sha256'])
    z=json.loads(b)
    if n!=expected_name(order,i) or any(z.get(k)!=v for k,v in meta.items()):
        raise ArithmeticError('Wrong recovered worker, exact topology or admission metadata')
    J=np.asarray(z['number_scalar_energy_and_centered_coefficients']);G=np.asarray(z['independently_accumulated_charge_energy_coefficients'])
    if J.shape!=(3,3) or G.shape!=(3,) or not np.isfinite(J).all() or not np.isfinite(G).all():
        raise ArithmeticError('Original independent finite moments are required')
    if np.min(J[:,:2])<0 or np.max(sign*G[:2])>0:
        raise ArithmeticError('Wrong gross moment signs or charged transfer sign partition')
    e=np.maximum(np.max(abs(J),axis=1),1e-65)
    if (np.max(abs(J[:,0]-J[:,1]-J[:,2])/e)>5e-13 or np.max(abs(m*J[0]+J[2]-J[1])/e[1])>5e-13 or
        abs(G[0]-G[1]-G[2])>5e-13*max(np.max(abs(G)),1e-65) or
        np.max(abs(G-(w*J[0]-J[1]))/np.maximum(w*abs(J[0])+abs(J[1]),1e-65))>5e-13):
        raise ArithmeticError('Original local scalar, centered, affine and independent charged energy gates must all close')
    return J,G


def aggregate(rows):
    J=np.asarray([k[0] for k in rows]);G=np.asarray([k[1] for k in rows])
    s=lambda x:np.apply_along_axis(fsum,0,x)
    return s(J),s(G),np.asarray([s(G[:CUT]),s(G[CUT:])])


def compare(root,fine_ref,archives,admission,places,sample=False):
    t=proof(root,fine_ref,archives);b=admission.read_bytes()
    if as_json(t)!=b:raise ArithmeticError('Independent actual recovered admission must replay')
    p=h(b);worker=h(Path(work.__code__.co_filename).read_bytes())
    limits=[d['limits'] for d in read(root/ARCHIVE)]
    a=t['legacy_recipe']
    if len(limits)!=COUNT or a['sign_layout']!=[CUT,COUNT-CUT] or a['authorized_scope']!=[.0015,.004]:
        raise ArithmeticError('Do not change historical topology, sign split or support')
    ids=SAMPLE if sample else range(COUNT)
    sets=[];raw=[]
    for j,x in enumerate(places,1):
        q=records(x,j,ids);raw.append({n:h(v) for n,v in q})
        sets.append([verify(v,j,i,limits,t,p,worker) for i,v in zip(ids,q,strict=True)])
    common=dict(branch=BRANCH,admission_sha256=p,evaluator_sha256=OLD_WORKER,
                recovery_worker_sha256=worker,raw_row_sha256=raw)
    if sample:
        return dict(scope='Only exact real positive and negative transfer control panels. No complete production or gate result.',
                    qualified_panel_ids=list(ids),local_checks='passed for both meshes, both signs',**common)
    x,y=map(aggregate,sets)
    drift=[abs(v-u)/np.maximum(np.maximum(abs(v),abs(u)),1e-65) for v,u in zip(x,y,strict=True)]
    maxes=[float(r.max()) for r in drift]
    return dict(scope='Complete recovered-route independent paired fixed-pole scope only; no physical population or convergence.',
                full_panels=COUNT,total_sign_partitions=[CUT,COUNT-CUT],original_gate=GATE,
                passed=max(maxes)<=GATE,max_relative_moments=maxes[0],max_relative_charge=maxes[1],
                max_relative_signed_charge=maxes[2],relative_drifts=[z.tolist() for z in drift],
                independent_results_by_mesh=[[v.tolist() for v in a] for a in (x,y)],**common)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='mode',required=True)
    z=s.add_parser('pack');z.add_argument('source',type=Path);z.add_argument('destination',type=Path);z.add_argument('order',type=int,choices=(1,2))
    w=s.add_parser('compare');w.add_argument('root',type=Path);w.add_argument('fine_ref',type=Path)
    w.add_argument('archives',type=Path,nargs=2);w.add_argument('admission',type=Path);w.add_argument('places',type=Path,nargs=2)
    for u in (z,w):u.add_argument('--sample',action='store_true')
    a=vars(p.parse_args());m=a.pop('mode')
    print(json.dumps((pack if m=='pack' else compare)(**a),indent=2,allow_nan=False))
