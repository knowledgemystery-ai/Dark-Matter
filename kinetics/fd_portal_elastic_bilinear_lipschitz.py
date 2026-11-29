"""Constrain momentum slopes of the continuous reciprocal rate witness."""
import argparse,json
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack,csr_matrix


def run(tape,collocation,midpoint):
    q=json.loads(tape.read_bytes())
    def read(p):
        if p.suffix=='.npz':
            with np.load(p,allow_pickle=False) as f:
                return dict(rows=[f['hard'],f['bilinear']])
        return json.loads(p.read_bytes())
    a=read(collocation)
    b=read(midpoint)
    edges=np.asarray(q['edges'])
    N=len(edges)
    M=np.asarray(q['integrated'])
    x=np.asarray(a['rows'][1]); y=np.asarray(b['rows'][1])
    H=np.empty((len(x)+len(y),len(M)))
    H[::2]=x;H[1::2]=y
    bulk=M[:,:3].T
    bulk=bulk/np.max(abs(bulk),axis=1)[:,None]
    rows=np.r_[bulk,H]
    _,s,vt=np.linalg.svd(rows,full_matrices=False)
    order=int(np.sum(s>s[0]*1e-11))
    B=vt[:order]
    links=[]
    for f,i,j in product(range(3),range(N),range(N)):
        if i>j: continue
        x0=f*N*N+i*N+j
        for k,l in ((i+1,j),(i,j+1)):
            if k<=l<N:
                dx=(edges[k]-edges[i])+(edges[l]-edges[j])
                links.append((x0,f*N*N+k*N+l,dx))
    ids=np.asarray([z for i,j,_ in links for z in (i,j,j,i)])
    lines=coo_matrix((np.tile([1.,-1.],2*len(links)),
                     (np.repeat(np.arange(2*len(links)),2),ids)),shape=(2*len(links),len(M))).tocsr()
    gaps=np.repeat([z for _,__,z in links],2)
    moment=csr_matrix(np.r_[100*rows,-100*rows])
    U=vstack((moment,lines)).tocsr()
    W=M[:,5]
    cost=-W/np.max(abs(W))
    all=[]
    for limit in (.03,.10,.30):
        rhs=np.r_[np.full(moment.shape[0],5e-7),np.minimum(2.,limit*gaps)]
        r=linprog(cost,A_eq=B,b_eq=np.zeros(order),A_ub=U,b_ub=rhs,bounds=[(-1.,1.)]*len(M),
                  method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        if not r.success:
            raise ArithmeticError(r.message)
        z=r.x
        d=r.upper.marginals.sum()-r.lower.marginals.sum()+rhs@r.ineqlin.marginals
        rem=cost-B.T@r.eqlin.marginals-U.T@r.ineqlin.marginals-r.upper.marginals-r.lower.marginals
        err=abs(d-r.fun)+np.sum(abs(rem))
        if np.max(abs(rows@z))>1e-8 or np.max(abs(lines@z)/gaps)>limit+1e-8 or err>1e-3:
            raise ArithmeticError("Slope or numerical witness checks failed")
        all.append(dict(normalized_slope=limit,physical_rate_slope=.01*limit,
            warm_fraction=.01*float(z@W/W.sum()),heat_maximum=.01*float(np.max(abs(H@z))),
            dual_enclosure=float(err),witness=z.tolist()))
    return dict(scope='Stipulated momentum slope bounds, frozen 257-point heat stress only.',
        heat_samples=len(H),rank=order,edges=edges.tolist(),results=all)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('tape','collocation','midpoint'): p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
