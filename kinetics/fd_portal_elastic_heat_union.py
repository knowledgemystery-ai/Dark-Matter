"""Fit reciprocal static heat witnesses on the interleaved union grid."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from fd_portal_elastic_refined_basis import optimize


def run(training_path,midpoint_path,hard_path,bilinear_path):
    def read(p):
        if p.suffix=='.npz':
            with np.load(p,allow_pickle=False) as f:
                return dict(chart_locations=f['chart_locations'],rows=[f['hard'],f['bilinear']])
        return json.loads(p.read_bytes())
    train=read(training_path)
    test=read(midpoint_path)
    x=np.asarray(train['chart_locations'])
    y=np.asarray(test['chart_locations'])
    if len(x)!=len(y)+1 or np.max(abs(y-(x[:-1]+x[1:])/2))>1e-13:
        raise ValueError('Expected exact nested midpoint chart')
    rank=[]
    for i,p in enumerate((hard_path,bilinear_path)):
        a=read(p)
        M=np.asarray(a['integrated'])
        edges=np.asarray(a['edges'])
        old=np.asarray(train['rows'][i])
        B=np.asarray(test['rows'][i])
        old_measure=np.asarray(a['heat'])
        old_measure/=np.sum(abs(old_measure),axis=1)[:,None]
        np.testing.assert_allclose(old,old_measure,rtol=2e-9,atol=2e-13)
        R=np.empty((len(x)+len(y),len(M)))
        R[::2]=old; R[1::2]=B
        out=optimize(M,edges,R)['cases']
        live=out['time_local']
        ty=.01*(R@live['witness'])
        if max(abs(ty))>1e-10:
            raise ArithmeticError('The fitted union condition fails on a saved physical row')
        rank.append(dict(basis=('piecewise_constant','bilinear')[i],source_sha256=sha256(p.read_bytes()).hexdigest(),
           raw_points=len(R),warm=live['shift_over_warm_for_one_percent'],rank=live['rank'],
           training_max_abs_heat=float(max(abs(ty[::2]))),midpoint_max_abs_heat=float(max(abs(ty[1::2]))),
           local_result=live))
    return dict(scope='129 initial plus 128 interleaved frozen heat rows; no continuum or live-trace claim.',
        training_sha256=sha256(training_path.read_bytes()).hexdigest(),
        midpoint_sha256=sha256(midpoint_path.read_bytes()).hexdigest(),results=rank)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('training_path','midpoint_path','hard_path','bilinear_path'):
        p.add_argument(name,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
