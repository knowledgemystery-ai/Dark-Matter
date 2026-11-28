"""Additional fixed-q tests at transfer bridge endpoints and crossing neighbors."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_three_azimuth_canary import N,three_node
from finite_mass_qed_timelike_pole_angular_reference import angle

CUTS={0: [0.0015,0.0015674614943771024],
      153: [0.002128431704458623,0.0021328021466529346],
      154: [0.0021328021466529346,0.0021349854498539304],
      233: [0.003893629051722604,0.004]}


def run(root,j):
    x,ch,_=setup(root,2)
    a,b=[read(root/f'fine-transfer-bridge-{i}.jsonl.gz')[j] for i in (0,1)]
    if a['panel']!=j or b['panel']!=j or a['limits']!=CUTS[j] or b['limits']!=CUTS[j]:
        raise ArithmeticError('Wrong parent, endpoint or adjacent transfer neighbor')
    q=sum(CUTS[j])/2
    k,w,R=x['k'],x['omega'],x['residue']
    E=np.hypot(q,x['mass'])
    def calc(n,kernel):
        t=perf_counter()
        ans=angle(ch,k,w,R,E,'T',8,(8,n),q,allow_future_spacelike=True,
                  mirror_azimuth=True,transverse_vertex_kernel=kernel)
        return ans,perf_counter()-t
    A,u=calc(N,None)
    B,v=calc(6,three_node)
    C,D=A[0],B[0]
    if min(C[:2])<0 or min(D[:2])<0:
        raise ArithmeticError('Gross channels should stay nonnegative')
    dr=abs(C-D)/max(max(C[:2]),1e-65)
    gross=abs(C[:2]-D[:2])/np.maximum(C[:2],1e-65)
    if max(max(dr),max(gross))>3e-10 or not np.array_equal(A[1],B[1]) or A[2:]!=B[2:]:
        raise ArithmeticError(('Three-node candidate differs on an endpoint or crossing neighbor',j,dr.tolist(),gross.tolist()))
    return dict(panel=j,q=q,CUT=CUTS[j],transfer_sign=int(np.sign(E-w)),orders=[8,8],
                stock_azimuth=N,heavy_candidate_azimuth=6,stock=C.tolist(),candidate=D.tolist(),
                maximum_gross_relative_defect=float(np.max(gross)),maximum_gross_normalized_defect=float(np.max(dr)),
                archive_sha256=x['archive_sha256'],support_counts=A[1].tolist(),angle_panels=A[2],
                local_wall_seconds_once=[u,v],
                scope='Fixed-q numerical canary only; no integrated or all-node equivalence claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('panel',type=int,choices=tuple(CUTS))
    a=p.parse_args()
    print(json.dumps(run(a.root,a.panel),indent=2,allow_nan=False))
