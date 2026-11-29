"""Resumable closed control, with raw state and ledgers at exact time subdivisions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import xlogy

from one_to_two_massive_donor_closed import MassiveClosed, observe

N_A=216
CLOCK=.02
STRIDE=2000
STATIC='a9d1b68f96b7fe60adb46fd36fe7a27a595542f263cd3fbc11bc745fc7324225'


def atom(path,w):
    t=path.with_name(path.name+'.tmp')
    with t.open('w',encoding='utf8') as f:
        json.dump(w,f,indent=2,allow_nan=False);f.write('\n')
    t.replace(path)


def run(ratio,steps,static_receipt,checkpoints):
    tag=round(100*ratio)
    st=static_receipt.read_bytes()
    if sha256(st).hexdigest()!=STATIC or observe(ratio)!=next(u for u in json.loads(st)['cases'] if u['ratio']==ratio):
        raise ArithmeticError('Exact published closed parent admission required')
    checkpoints.mkdir(parents=True,exist_ok=True)
    A=MassiveClosed(ratio,N_A);k=A.k;n=k.nq
    h=CLOCK/steps
    sources=[Path(A.step.__code__.co_filename),Path(A.balances.__code__.co_filename),Path(k.event.__code__.co_filename),Path(__file__)]
    provenance=dict(static_sha256=STATIC,parent_shells=N_A,steps=steps,
                    configuration=[n,CLOCK,STRIDE,len(k.wp),ratio],
                    source_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in sources})
    y0=A.seed();y=y0.copy()
    def entropy(arr):
        B,Ch,A0=arr[:n],arr[n:2*n],arr[2*n:]
        inv=np.zeros_like(B);np.divide(1.,B,out=inv,where=B>1e-300)
        bos=np.log1p(B)+B*np.log1p(inv)
        def ferm(f):return -xlogy(f,f)-xlogy(1-f,1-f)
        return float(np.dot(k.phi_volume,bos)+np.dot(k.chi_volume,ferm(Ch))+np.dot(A.volume,ferm(A0)))
    s0=entropy(y0);last_entropy=s0
    prior=0
    G=L=0.
    clocks=[]
    def validate(arr,g,l):
        if arr.shape!=(2*n+N_A,) or min(arr)<0 or max(arr[n:])>1 or not np.isfinite(arr).all():
            raise ArithmeticError('State is not physical')
        s,d,a,e=A.balances(arr-y0)
        if g>0 and max(abs(s+a),abs(d+a),abs(e))/g>2e-8:
            raise ArithmeticError('Two count invariants and closed energy must agree')
        if l<0 or l>g:
            raise ArithmeticError('Activity fraction is invalid')
        return s,d,a,e
    for i in range(STRIDE,steps+1,STRIDE):
        p=checkpoints/f'masslive{tag}-n{steps}-i{i}.json'
        if not p.exists():
            if any((checkpoints/f'masslive{tag}-n{steps}-i{j}.json').exists() for j in range(i+STRIDE,steps+1,STRIDE)):
                raise ArithmeticError('Missing interior atomic checkpoint')
            break
        x=json.loads(p.read_bytes());y=np.asarray(x['state'])
        G,L=x['gross_and_limiter'];prior=i
        if x['identity']!=provenance or x['step']!=i:
            raise ArithmeticError('Checkpoint cannot mix executable source, clock or mesh')
        validate(y,G,L)
        now=entropy(y)
        if not np.isclose(now,x['entropy'],rtol=0,atol=2e-14) or now<last_entropy-2e-13:
            raise ArithmeticError('Restored entropy lost its closed-system sampling invariant')
        last_entropy=now
        clocks=x['clocks']
    def record(i,s,d,a,e):
        tr=k.phi_volume*y[:n]
        l,r=k.edges[:-1],k.edges[1:]
        f=np.maximum(np.minimum(.003,r)**3-l**3,0)/(r**3-l**3)
        z=dict(cold_q003=float(np.dot(tr,f)/s),tGamma=.01 if i==steps//2 else .02,scalar_N=s,donor_increase_N=d,parent_decrease_N=-a,
               parent_net_number_fraction=-a/float(np.dot(A.volume,y0[2*n:])),
               parent_net_energy_fraction=-float(np.dot(A.volume*A.en,y[2*n:]-y0[2*n:]))/float(np.dot(A.volume*A.en,y0[2*n:])),
               cold_shell_mean_fraction=float(np.sum(tr[k.avg_q<.1])/s),
               closed_energy_difference=e,entropy_increase=entropy(y)-s0)
        clocks.append(z)
    for i in range(prior+1,steps+1):
        p,g,l=A.step(y,h);r,gg,ll=A.step(p,h);y=(y+r)/2
        G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if i%STRIDE==0 or i in (steps//2,steps):
            s,d,a,e=validate(y,G,L)
            now=entropy(y)
            if now<last_entropy-2e-13:
                raise ArithmeticError('Closed entropy decreased at output checkpoint')
            last_entropy=now
            if i in (steps//2,steps):record(i,s,d,a,e)
            if i%STRIDE==0:
                atom(checkpoints/f'masslive{tag}-n{steps}-i{i}.json',
                     dict(identity=provenance,step=i,gross_and_limiter=[G,L],entropy=last_entropy,clocks=clocks,state=y.tolist()))
    if [h['tGamma'] for h in clocks]!=[.01,.02]:
        raise ArithmeticError('Require both original comparison clocks')
    return dict(scope='Finite closed massive donor at fixed prescribed rest width; no physical hierarchy or cosmic bath.',
                identity=provenance,clocks=clocks,gross_energy_limiter_fraction=L/G,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('ratio',type=float,choices=(.5,.9))
    p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('static_receipt',type=Path)
    p.add_argument('checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
