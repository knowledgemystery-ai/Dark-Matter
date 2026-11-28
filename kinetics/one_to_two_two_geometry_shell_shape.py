"""Shape-only comparisons on exact matched receiving shells across two admitted integrators."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model

Q='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
A='59feec6674411a2d76c94ddbbd3b897205fe9e582c3b967bc4aa7b78f49d327e'
L='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'


def expect(p,expected):
    a=p.read_bytes()
    b=gzip.decompress(a) if p.suffix=='.gz' else a
    if sha256(b).hexdigest()!=expected:
        raise ArithmeticError('Require exact already published lane: '+p.name)
    return json.loads(b)


def shape(p,q,k):
    if p.shape!=q.shape or len(p)!=k.nq or min(p)<0 or min(q)<0:
        raise ArithmeticError('Matched positive shell mass only')
    a=p/p.sum();b=q/q.sum()
    d=a-b
    at=int(np.argmax(abs(np.cumsum(d))))
    return dict(total_variation=float(.5*np.sum(abs(d))),
                max_cumulative_share_difference=float(max(abs(np.cumsum(d)))),
                maximizing_shell_upper_q=float(k.edges[at+1]),
                signed_mean_q_difference=float(np.dot(d,k.avg_q)))


def state(x,age,steps,k):
    y=np.asarray(x['terminal_state'])
    if ((x['grid_index'],x['seed'],x['tGamma'],x['n_steps'])!=(2,.99,age,steps)
       or y.shape!=(2*k.nq,) or min(y)<0 or max(y[k.nq:])>1 or not np.isfinite(y).all()):
        raise ArithmeticError('Wrong finite state or nonmatching shell chart')
    mass=y[:k.nq]*k.phi_volume
    if abs(mass.sum()/x['n_generated']-1)>2e-14:
        raise ArithmeticError('Reconstructed shell number did not reclose')
    return mass


def run(q_root,angle_root,late_root,old_q,old_angle,later):
    q=expect(old_q,Q);a=expect(old_angle,A);l=expect(later,L)
    k=model(2); out=[]
    for age,ns in ((.01,(4000,8000)),(.02,(8000,16000))):
        Qm=[];Am=[]
        for j,n in enumerate(ns):
            if age==.01:
                w=expect(q_root/f'order2-n{n}.json.gz',q['comparisons'][1]['clocks'][j]['raw_sha256'])
                v=expect(angle_root/f'refine2-{n}.json.gz',a['curves'][2]['clocks'][j]['raw_sha256'])
                Qm.append(state(w['flow'],age,n,k));Am.append(state(v['finite_flow'],age,n,k))
            else:
                for j0,f,m in ((0,'qE2',Qm),(1,'split240',Am)):
                    w=expect(late_root/f'{f}-{n}.json.gz',l['results'][j0]['records'][j]['raw_sha256'])
                    m.append(state(w['flow'],age,n,k))
        out.append(dict(tGamma=age,timestep_pair=list(ns),
                        both_geometry_shape_at_finest=shape(Qm[1],Am[1],k),
                        q_first_time_shape=shape(*Qm,k),angle_time_shape=shape(*Am,k)))
    return dict(scope='Normalized shell shape comparison at fixed 180 receiving shells and fixed lab age. Not a spatial or cosmological convergence claim.',
                reference_manifest=[Q,A,L],comparisons=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('q_root','angle_root','late_root','old_q','old_angle','later'):p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
