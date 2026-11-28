"""Independent candidate bridge shard, never the original stock refinement."""
import argparse
import fcntl
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_future_q_support_pilot import candidates
from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_three_azimuth_canary import N,three_node
from finite_mass_qed_native_transfer_three_azimuth_checkpoint import plan
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load


def row(root,recipe,i,edges,d,ch,w,R,m):
    qorder,cos,radial=recipe['outer_rule']
    lo,hi=edges[i:i+2]
    x,g=roots_legendre(qorder)
    qs=(lo+hi)/2+(hi-lo)*x/2
    ws=(hi-lo)*g/2
    scalar=np.asarray(d['scalar_momentum_edges'])
    occ=np.r_[0.,d['endpoint_scalar_occupations'],0.]
    ix=np.searchsorted(scalar,qs)
    if min(ix)!=max(ix):
        raise ArithmeticError('Panel must not smear native scalar histogram shell')
    f=occ[ix[0]]
    mat=np.zeros((3,3))
    errs=[]
    for q,z in zip(qs,ws,strict=True):
        E=np.hypot(m,q)
        (A,B,D),_,_,err=angle(ch,.0015,w,R,E,'T',cos,(radial,6),q,allow_future_spacelike=True,
                             mirror_azimuth=True,transverse_vertex_kernel=three_node)
        X=z*q*q/E*np.array([(1+f)*A,f*B,A+f*D])
        mat+=np.outer([1.,E,q*q/(E+m)],X)
        errs.append(err)
    scale=np.maximum(np.max(abs(mat),axis=1),1e-65)
    if (not np.isfinite(mat).all() or np.any(mat[:,:2]<0) or
            np.max(abs(mat[:,0]-mat[:,1]-mat[:,2])/scale)>5e-13 or
            np.max(abs(m*mat[0]+mat[2]-mat[1])/scale[1])>5e-13):
        raise ArithmeticError('Candidate local affine and centered moment closures both required')
    return dict(panel=i,limits=[float(lo),float(hi)],effective_azimuth=N,candidate='quadratic-three-node',
                outer_rule=recipe['outer_rule'],coefficient_hash=hashlib.sha256(mat.astype('<f8').tobytes()).hexdigest(),
                exact_canary_hashes=recipe['canary_receipt_hashes'],runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                candidate_kernel_sha256=recipe['candidate_kernel_sha256'],maximum_angular_defect=max(errs),
                number_scalar_energy_and_centered_coefficients=mat.tolist())


def run(root,control,scratch,order,start,stop):
    # All six exact pointwise controls are required even for a one-panel trial.
    recipe=plan(root,control,order,8)
    if not 0<=start<stop<=recipe['total_panels'] or stop-start>8:
        raise ArithmeticError('Only disjoint shards up to eight consecutive panels are allowed')
    meta,ch,_=setup(root,2)
    d,ch0,_=load('fine')
    if (ch[0].m,ch[1].m)!=(ch0[0].m,ch0[1].m):
        raise ArithmeticError('Frozen native chart changed')
    w,R,m=(meta[j] for j in ('omega','residue','mass'))
    e,_=candidates(d,ch,.0015,w,m,*recipe['scope'])
    old=read(root/'fine-transfer-bridge-1.jsonl.gz')
    if len(e)!=235 or any(e[i:i+2].tolist()!=v['limits'] for i,v in enumerate(old)):
        raise ArithmeticError('No changing the registered full scalar panel topology')
    scratch.mkdir(parents=True,exist_ok=True)
    for i in range(start,stop):
        out=scratch/f'candidate-{order}-{i:03d}.json'
        with out.with_suffix('.lock').open('ab') as lock:
            fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
            if out.exists():
                raise ArithmeticError('Do not recompute or overwrite an existing evidence shard')
            value=row(root,recipe,i,e,d,ch,w,R,m)
            tmp=out.with_suffix('.new')
            with tmp.open('x',encoding='utf-8') as w0:
                print(json.dumps(value,indent=2,allow_nan=False),file=w0,flush=True)
            tmp.rename(out)
            print(f'candidate exact panel {i} done',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','control','scratch'):
        p.add_argument(name,type=Path)
    for name in ('order','start','stop'):
        p.add_argument(name,type=int)
    a=p.parse_args()
    run(**vars(a))
