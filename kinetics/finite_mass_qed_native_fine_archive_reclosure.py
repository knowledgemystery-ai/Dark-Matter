"""Independent reconstruction of fully published fine N34 ledgers after workspace recovery."""
import argparse
from hashlib import sha256
import json
from math import fsum
from pathlib import Path
import tarfile

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_transfer_three_azimuth_checkpoint import plan
from finite_mass_qed_timelike_pole_batched_absorption_reference import load

REF='0d4668518eec195dc1b2990e1a6e58245be26c5c6ab5560d076ba6be9fa07277'
ARCHIVES=('19cac2721a58c2649a9af23b2690795ff7ce2bb5ce697f4543bb1ce4bdfd6f67',
          '190421acf926388dbbdbfe1ed05689ca9f40df8d94b150f1399f9b407d4bb66f')
RUNNER='dceb198f566c263af3d499e14d6f47ecbd2014a24c4f3a179bbe8dbd2b19b069'
GATE=3e-5
SPLIT=154


def grow(root,control,r,archives):
    b=r.read_bytes()
    old=json.loads(b)
    if sha256(b).hexdigest()!=REF:
        raise ArithmeticError('Exact archived original numerical benchmark required')
    source=read(root/'fine-transfer-bridge-0.jsonl.gz')
    n=len(source)
    if (n!=234 or old['total_panels']!=n or old['q']!=[.0015,.004] or
          old['sign_panels']!=[SPLIT,n-SPLIT] or old['effective_azimuth']!=34 or old['gate']!=GATE):
        raise ArithmeticError('Unequal affine fixed support or gate')
    w=source[0]['omega']
    m=load('fine')[0]['checkpoints'][-1]['scalar_pole_over_T']
    sums=[];pairs=[]
    for mesh,(path,h) in enumerate(zip(archives,ARCHIVES,strict=True),1):
        if sha256(path.read_bytes()).hexdigest()!=h:raise ArithmeticError('Exact candidate tar required')
        recipe=plan(root,control,mesh,8)
        with tarfile.open(path,'r:gz') as t:
            files=t.getmembers()
            names=[f'candidate-{mesh}-{i:03d}.json' for i in range(n)]
            if [f.name for f in files]!=names or any(not t.isfile() or t.size>65536 for t in files):
                raise ArithmeticError('Complete exact immutable names and ordering required')
            digest={};vals=[]
            for i,f in enumerate(files):
                raw=t.extractfile(f).read();z=json.loads(raw)
                digest[f.name]=sha256(raw).hexdigest()
                wanted=dict(panel=i,limits=source[i]['limits'],outer_rule=list(recipe['outer_rule']),
                          exact_canary_hashes=recipe['canary_receipt_hashes'],
                          candidate_kernel_sha256=recipe['candidate_kernel_sha256'],
                          runner_sha256=RUNNER,effective_azimuth=34,candidate='quadratic-three-node')
                if any(z.get(k)!=v for k,v in wanted.items()):raise ArithmeticError(('Source/geometry mismatch',mesh,i,[(k,z.get(k),v) for k,v in wanted.items() if z.get(k)!=v]))
                x=np.asarray(z['number_scalar_energy_and_centered_coefficients'])
                if x.shape!=(3,3) or not np.isfinite(x).all() or np.min(x[:,:2])<0:
                    raise ArithmeticError('Bad coefficient tensor')
                a=np.maximum(np.max(abs(x),axis=1),1e-65)
                if (sha256(x.astype('<f8').tobytes()).hexdigest()!=z['coefficient_hash'] or
                    not 0<=z['maximum_angular_defect']<5e-13 or
                    np.max(abs(x[:,0]-x[:,1]-x[:,2])/a)>5e-13 or
                    np.max(abs(m*x[0]+x[2]-x[1])/a[1])>5e-13):
                    raise ArithmeticError('Local closures or row coefficient hash failed')
                vals.append(x)
            if digest!=old['individual_original_file_sha256'][mesh-1]:
                raise ArithmeticError('A saved raw panel changed')
        a=np.asarray(vals);g=(w-m)*a[:,0]-a[:,2]
        if not np.all(g[:SPLIT,:2]>=0) or not np.all(g[SPLIT:,:2]<=0):
            raise ArithmeticError('Charged signed-partition support changed')
        def s(t): return np.apply_along_axis(fsum,0,t)
        z=(s(a),s(g),np.array([s(g[:SPLIT]),s(g[SPLIT:])]))
        if [u.tolist() for u in z]!=old['results_by_candidate_order'][mesh-1]:
            raise ArithmeticError('Every published numerical aggregate must reproduce exactly')
        sums.append(z);pairs.append(dict(mesh=mesh,records=len(digest),archive_sha256=h))
    fields=('relative_drift_moments','relative_drift_total_charged','relative_drift_before_after_charged')
    gates=('max_relative_number_scalar_centered','max_relative_total_charged','max_relative_independent_charged_signs')
    results={}
    for x,y,k,j in zip(*sums,fields,gates,strict=True):
        e=abs(x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-65)
        if e.tolist()!=old[k] or float(e.max())!=old[j] or e.max()>GATE:
            raise ArithmeticError('Exact published paired gate did not reproduce')
        results[j]=float(e.max())
    if old['accepted_candidate_pair'] is not True:
        raise ArithmeticError('A rejection cannot be treated as sufficient')
    return dict(scope='Independent recovery audit of already published fine N34 pair. No repair of missing historical admission modules and no authorization of third production.',
                confirmed_fine_pair_sha256=REF,exact_234_panels_and_154_80_sign_partition=True,
                archived_meshes=pairs,original_gate=GATE,paired_reproduced_maxima=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','control','r'):p.add_argument(name,type=Path)
    p.add_argument('archives',type=Path,nargs=2);a=p.parse_args()
    print(json.dumps(grow(**vars(a)),indent=2,allow_nan=False))
