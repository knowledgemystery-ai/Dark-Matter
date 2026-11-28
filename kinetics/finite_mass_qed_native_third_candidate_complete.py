"""Archive and validate two complete native third-chart candidate meshes."""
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
from finite_mass_qed_native_third_candidate_admission import ARCHIVE,run as certify
from finite_mass_qed_native_transfer_three_azimuth_full_receipt import GATE,compare

COUNT=336
CUT=223
FROZEN_WORKER='869d75bc37c60fdcdcb91a03ce788d040a53ced44d9de461499c0aad4997f855'


def records(path,order):
    names=[f'third-candidate-{order}-{k:03d}.json' for k in range(COUNT)]
    if path.is_dir():
        have=sorted(p.name for p in path.glob(f'third-candidate-{order}-*.json'))
        if have!=names:
            raise ArithmeticError('Every exact third candidate panel is required, no partial result')
        return [(n,(path/n).read_bytes()) for n in names]
    with tarfile.open(path,mode='r:gz') as t:
        got=t.getmembers()
        if [x.name for x in got]!=names or any(not r.isfile() or r.size>65536 for r in got):
            raise ArithmeticError('Complete exact ordered third candidate archive required')
        return [(a.name,t.extractfile(a).read()) for a in got]


def pack(source,destination,order):
    a=records(source,order)
    t=BytesIO()
    with tarfile.open(fileobj=t,mode='w',format=tarfile.USTAR_FORMAT) as f:
        for n,p in a:
            h=tarfile.TarInfo(n);h.size=len(p);h.mode=0o644;h.mtime=0
            f.addfile(h,BytesIO(p))
    blob=gzip.compress(t.getvalue(),compresslevel=9,mtime=0)
    with destination.open('xb') as f:
        f.write(blob)
    if records(destination,order)!=a:
        raise ArithmeticError('Do not accept a non-exact restored node archive')
    return dict(order=order,records=len(a),gzip_tar_sha256=sha256(blob).hexdigest())


def validated(rows,original_limits,admission,order):
    if len(rows)!=COUNT or len(original_limits)!=COUNT or admission['sign_layout']!=[CUT,COUNT-CUT]:
        raise ArithmeticError('Both exact identical support ledgers and sign split required')
    w=admission['omega'];m=admission['scalar_mass']
    W=[];C=[]
    for i,((name,data),L) in enumerate(zip(rows,original_limits,strict=True)):
        a=json.loads(data)
        s=-1 if i<CUT else 1
        target=dict(panel=i,grid='third',limits=L,outer_rule=admission['observed_outer_meshes'][order-1],
                    effective_azimuth=admission['output_azimuth'],
                    branch='third-candidate-three-heavy-node',sign_of_scalar_transfer=s,
                    source_sha256=FROZEN_WORKER,source_scope_sha256=admission['archive'],
                    independently_accepted_fine_receipt_sha256=admission['independent_fine_certificate_sha256'],
                    geometry_proxy_archive_sha256=admission['geometry_proxy_archive_sha256'],
                    four_method_control_sha256=admission['four_control_hashes'])
        if name!=f'third-candidate-{order}-{i:03d}.json' or any(a.get(k)!=v for k,v in target.items()):
            raise ArithmeticError('The exact third worker, interval provenance or sign does not match')
        J=np.asarray(a['number_scalar_energy_and_centered_coefficients'])
        G=np.asarray(a['independently_accumulated_charge_energy_coefficients'])
        if J.shape!=(3,3) or G.shape!=(3,) or not np.isfinite(J).all() or not np.isfinite(G).all() or np.min(J[:,:2])<0 or np.max(s*G[:2])>0:
            raise ArithmeticError('Third complete archive contains an invalid coefficient or side sign')
        p=np.maximum(np.max(abs(J),axis=1),1e-65)
        if (np.max(abs(J[:,0]-J[:,1]-J[:,2])/p)>5e-13 or
            np.max(abs(m*J[0]+J[2]-J[1])/p[1])>5e-13 or
            abs(G[0]-G[1]-G[2])>5e-13*max(np.max(abs(G)),1e-65) or
            np.max(abs(G-(w*J[0]-J[1]))/np.maximum(w*abs(J[0])+abs(J[1]),1e-65))>5e-13):
            raise ArithmeticError('Independent total, affine or scalar/centered energy checks did not close')
        W.append(J);C.append(G)
    group=lambda v:np.array([fsum(z) for z in np.asarray(v).T])
    j=np.asarray(W)
    scalar=np.array([[fsum(j[:,i,k]) for k in (0,1,2)] for i in (0,1,2)])
    return scalar,group(C),np.array([group(C[:CUT]),group(C[CUT:])])


def run(root,fine_controls,fine_stored,fine_archives,places):
    a=certify(root,fine_controls,fine_stored,fine_archives)
    if a['authorized_scope']!=[.0015,.004] or a['output_azimuth']!=34:
        raise ArithmeticError('Wrong archived third fixed scope')
    limits=[r['limits'] for r in read(root/ARCHIVE)]
    x=[records(p,m) for m,p in enumerate(places,1)]
    z=[validated(t,limits,a,m) for m,t in enumerate(x,1)]
    c=compare(*z)
    if c['gate']!=GATE:
        raise ArithmeticError('Original paired acceptance gate changed')
    return dict(scope='Two original complete, independently-tagged candidate third N34 meshes on the fixed pole only. Retains either acceptance or rejection; no join, transfer continuum, EOS or population inference.',
                total_panels=COUNT,sign_panels=[CUT,COUNT-CUT],grid='third',q=a['authorized_scope'],
                exact_admission_archive_sha256=a['archive'],exact_prerequisite_fine_sha256=a['independent_fine_certificate_sha256'],
                **c,results_by_mesh=[[x.tolist() for x in t] for t in z],
                exact_original_file_sha256=[{n:sha256(s).hexdigest() for n,s in t} for t in x])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest='mode',required=True)
    w=s.add_parser('pack')
    w.add_argument('source',type=Path);w.add_argument('destination',type=Path);w.add_argument('order',type=int,choices=(1,2))
    r=s.add_parser('compare')
    for k in ('root','fine_controls','fine_stored'):
        r.add_argument(k,type=Path)
    r.add_argument('fine_archives',type=Path,nargs=2);r.add_argument('places',type=Path,nargs=2)
    a=vars(p.parse_args());mode=a.pop('mode')
    print(json.dumps((pack if mode=='pack' else run)(**a),indent=2,allow_nan=False))
