"""Independent exact-tagged third candidate worker; do not start before fine admission."""
import argparse
import fcntl
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_third_candidate_admission import ARCHIVE,run as certify
from finite_mass_qed_native_transfer_three_azimuth_canary import three_node
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load,pole


def sign_and_transfer(q,m,w):
    delta=F(float(q))**2+F(float(m))**2-F(float(w))**2
    if delta==0:
        raise ArithmeticError('A scalar quadrature node cannot lie exactly on the declared cut')
    return (1 if delta>0 else -1),float(delta)/(np.hypot(m,q)+w)


def evaluate(i,card,ch,w,R,m,bounds,outer):
    a,b=bounds
    def radial(n):
        x,y=roots_legendre(n)
        return (a+b)/2+(b-a)*x/2,(b-a)*y/2
    q,k=radial(outer[0])
    ed=np.asarray(card['scalar_momentum_edges'])
    f=np.r_[0.,card['endpoint_scalar_occupations'],0.]
    u=np.searchsorted(ed,q)
    if min(u)!=max(u):
        raise ArithmeticError('One exact original panel must not cross a scalar histogram edge')
    pop=f[u[0]]
    N=[]
    H=[]
    expected=1 if i>=223 else -1
    for p,x in zip(q,k,strict=True):
        E=np.hypot(m,p)
        s,T=sign_and_transfer(p,m,w)
        if s!=expected:
            raise ArithmeticError('The original panel crosses the exact binary transfer sign')
        A,B,D=angle(ch,.0015,w,R,E,'T',outer[1],(outer[2],6),p,allow_future_spacelike=True,
                    mirror_azimuth=True,transverse_vertex_kernel=three_node)[0]
        z=x*p*p/E*np.asarray([(1+pop)*A,pop*B,A+pop*D])
        N.append(np.outer([1.,E,p*p/(E+m)],z))
        # Independent signed transfer before adding any opposite-side panels.
        H.append(-T*z)
    J=np.sum(N,axis=0)
    G=np.sum(H,axis=0)
    X=(w-m)*J[0]-J[2]
    scale=np.maximum(np.max(abs(J),axis=1),1e-65)
    if (not np.isfinite([*J,G]).all() or np.any(J[:,:2]<0.) or
        np.max(abs(J[:,0]-J[:,1]-J[:,2])/scale)>5e-13 or
        np.max(abs(X-G)/np.maximum(w*abs(J[0])+abs(J[1]),1e-65))>5e-13 or
        np.max(s*G[:2])>0):
        raise ArithmeticError('Independent candidate number, energy and signed transfer ledgers failed')
    return dict(panel=i,grid='third',limits=bounds,outer_rule=outer,effective_azimuth=34,
                branch='third-candidate-three-heavy-node',sign_of_scalar_transfer=expected,
                number_scalar_energy_and_centered_coefficients=J.tolist(),
                independently_accumulated_charge_energy_coefficients=G.tolist())


def run(root,fine_controls,fine_stored,fine_archives,scratch,order,shard,start,stop):
    two=certify(root,fine_controls,fine_stored,fine_archives)
    assigned=two['groups'][shard]['panels']
    if not 0<=start<stop<=len(assigned) or stop-start>8:
        raise ArithmeticError('Use one segment of no more than eight assigned panels')
    d,ch,_=load('third')
    m=d['checkpoints'][-1]['scalar_pole_over_T']; w,R=pole(ch,'T',.0015)
    a=read(root/ARCHIVE)
    if m!=two['scalar_mass'] or w!=two['omega']:
        raise ArithmeticError('The planned third held state changed')
    meta=sha256(Path(__file__).read_bytes()).hexdigest()
    scratch.mkdir(parents=True,exist_ok=True)
    for i in assigned[start:stop]:
        f=scratch/f'third-candidate-{order}-{i:03d}.json'
        with f.with_suffix('.lock').open('ab') as lock:
            fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
            if f.exists():
                raise ArithmeticError('Do not silently rewrite a previously completed exact row')
            row=evaluate(i,d,ch,w,R,m,a[i]['limits'],two['observed_outer_meshes'][order-1])
            row.update(source_sha256=meta,source_scope_sha256=two['archive'],
                       independently_accepted_fine_receipt_sha256=two['independent_fine_certificate_sha256'],
                       geometry_proxy_archive_sha256=two['geometry_proxy_archive_sha256'],
                       four_method_control_sha256=two['four_control_hashes'])
            stage=f.with_suffix('.new')
            with stage.open('x',encoding='utf-8') as t:
                print(json.dumps(row,indent=2,allow_nan=False),file=t,flush=True)
            stage.rename(f)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','fine_controls','fine_stored'):p.add_argument(k,type=Path)
    p.add_argument('fine_archives',type=Path,nargs=2)
    p.add_argument('scratch',type=Path)
    p.add_argument('order',type=int,choices=(1,2))
    p.add_argument('shard',type=int,choices=range(4))
    p.add_argument('start',type=int);p.add_argument('stop',type=int)
    a=p.parse_args();run(**vars(a))
