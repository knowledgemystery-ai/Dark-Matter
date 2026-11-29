"""Stress adjacent reciprocal event bins without changing the archived measures."""
import argparse,gzip,json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def edges_for(n):
    result=[]
    for f,a,b in product(range(3),range(n),range(n)):
        if a>b:
            continue
        i=f*n*n+a*n+b
        for c,d in ((a+1,b),(a,b+1)):
            if c<=d<n:
                result.append((i,f*n*n+c*n+d))
    return result


def run(receipt,panels=64):
    v=receipt.read_bytes()
    a=json.loads(gzip.decompress(v) if receipt.suffix=='.gz' else v)
    r=a['cases'][str(panels)] if 'local_normalized_heat' not in a else a
    M=np.asarray(r['per_bin'])
    heat=np.asarray(r['local_normalized_heat'])
    n=len(r['edges'])-1
    global_rows=M[:,:3].T
    global_rows/=np.max(abs(global_rows),axis=1)[:,None]
    W=M[:,5]
    cost=-W/np.max(abs(W))
    pairs=edges_for(n)
    p=len(pairs)
    columns=np.asarray([z for pair in pairs for z in (*pair,*reversed(pair))])
    B=coo_matrix((np.tile([1.,-1.],2*p),(np.repeat(np.arange(2*p),2),columns)),shape=(2*p,len(M))).tocsr()
    results={}
    for name,base in [('integrated',global_rows),('all_heat_samples',np.r_[global_rows,heat])]:
        _,s,vt=np.linalg.svd(base,full_matrices=False)
        rank=int(np.sum(s>s[0]*1e-11))
        E=vt[:rank]
        data=[]
        for slope in (.10,.25,.50,2.):
            u=np.full(2*p,slope)
            a=linprog(cost,A_eq=E,b_eq=np.zeros(rank),A_ub=B,b_ub=u,bounds=[(-1.,1.)]*len(M),method='highs',
                      options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            if not a.success:
                raise ArithmeticError('Box smoothing optimize failed')
            y=a.x
            dual=a.upper.marginals.sum()-a.lower.marginals.sum()+u@a.ineqlin.marginals
            res=cost-E.T@a.eqlin.marginals-B.T@a.ineqlin.marginals-a.upper.marginals-a.lower.marginals
            if abs(a.fun-dual)>1e-8 or np.max(abs(res))>1e-8 or np.max(abs(B@y))>slope+1e-8 or np.max(abs(base@y))>1e-8:
                raise ArithmeticError('Numerical feasibility or dual bound was not reproduced')
            data.append(dict(slope=slope,shift_over_warm_for_one_percent=.01*float(y@W/W.sum()),
                             max_residual=float(np.max(abs(base@y))),witness=y.tolist()))
        results[name]=data
    return dict(panels=panels,results=results)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    p.add_argument('--panels',type=int,default=64)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
