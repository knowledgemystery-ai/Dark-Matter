"""Common event rate from interpolated quantum odds, conservative fixed-bath trial."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from one_to_two_partial_burst_control import STOCK, GRIDS, stock, solve


def pair_logits(f,i,w,bose):
    lo=f[i];hi=f[i+1]
    use_lo=w<1;use_hi=w>0
    zero=(use_lo & (lo==0)) | (use_hi & (hi==0))
    if bose:
        def log(x):
            y=np.ones_like(x)
            np.divide(1.,x,out=y,where=x>1e-300)
            return np.where(x>1e-300,np.log1p(y),700.)
        eta=(1-w)*log(lo)+w*log(hi)
        return np.where(zero,0.,1/np.expm1(eta)),np.zeros_like(zero)
    one=(use_lo & (lo==1)) | (use_hi & (hi==1))
    def log(x):
        y=np.where((x>0)&(x<1),x,.5)
        return np.log(y)-np.log1p(-y)
    f=expit((1-w)*log(lo)+w*log(hi))
    return np.where(zero,0.,np.where(one,1.,f)),zero&one


class EntropyEventTrial(stock.FlatThermalDecay):
    def event(self,y,stimulated=True):
        p=np.maximum(y[:self.nq],0)
        c=np.clip(y[self.nq:],0,1)
        fp,_=pair_logits(p,self.ip,self.wp,True)
        fc,blocked=pair_logits(c,self.ic,self.wc,False)
        a=self.parent_fermi
        F=a*(1-fc)*(1+fp if stimulated else 1.)
        B=(1-a)*fc*fp
        return np.where(blocked,0,self.rateprefactor*(F-B)),self.rateprefactor*(F+B),blocked

    def event_gain_loss(self,y,stimulated=True):
        r,_,_=self.event(y,stimulated)
        for i in (0,1):
            wp=self.wp if i else 1-self.wp
            for j in (0,1):
                wc=self.wc if j else 1-self.wc
                yield self.ip+i,self.ic+j,r*wp*wc

    def conservation(self,y,bose=True):
        r,g,b=self.event(y,bose)
        d=self.rhs(0.,y,bose)
        energy=self.chi_volume*self.avg_q
        B=np.dot(self.phi_volume*self.avg_q,d[:self.nq])+np.dot(energy,d[self.nq:])
        E=np.dot(self.parentE,r)
        C=max(float(np.dot(self.parentE,g)),1e-100)
        N0=float(np.dot(d[:self.nq],self.phi_volume))
        N1=float(np.dot(d[self.nq:],self.chi_volume))
        return dict(relative_gross_energy_defect=float(abs(B-E)/C),
                    relative_gross_paired_count_defect=float(abs(N0-N1)/max(np.sum(g),1e-100)),
                    blocked_mixed_fermion_stencils=int(b.sum()))

    def gate(self):
        n=self.nq
        xi=np.r_[1/np.expm1(self.avg_q),expit(-self.avg_q)]
        r,g,b=self.event(xi)
        err=float(np.max(abs(r)/np.maximum(g,1e-100)))
        if err>2e-12 or b.any():
            raise ArithmeticError('The true common-temperature discrete thermal occupations are not equilibrated')
        y=np.r_[np.linspace(0,6.,n),np.linspace(0,1.,n)]
        y[0:n:3]=0
        c=y[n:];c[0::3]=0;c[1::3]=1
        d=self.rhs(0,y)
        sc=float(np.min(d[:n][y[:n]==0]))
        lo=float(np.min(d[n:][c==0]))
        hi=float(np.max(d[n:][c==1]))
        g0=self.conservation(y)
        if min(sc,lo)<-1e-14 or hi>1e-14 or max(g0[v] for v in g0 if v.startswith('relative'))>2e-13:
            raise ArithmeticError('Quantum capacities and paired moments must hold concurrently')
        return dict(common_T_all_events_max_relative_gross_residual=err,
                    physical_boundary_min_scalar_empty=sc,physical_boundary_min_fermion_empty=lo,
                    physical_boundary_max_fermion_full=hi,random_fixture_paired_checks=g0)


def model(g):
    if sha256(Path(stock.__file__).read_bytes()).hexdigest()!=STOCK:
        raise ArithmeticError('Exact original geometry and parent bath only')
    return EntropyEventTrial(*GRIDS[g])


def run(g,xi=None,tight=False):
    m=model(g)
    a=m.gate()
    out=dict(grid_index=g,grid=list(GRIDS[g]),original_source_sha256=STOCK,gate=a)
    if xi is not None:
        k=solve(m,xi,True,tight)
        y=np.r_[k['terminal_bose_occupation'],k['terminal_daughter_occupation']]
        h=m.conservation(y)
        if max(h[v] for v in h if v.startswith('relative'))>2e-13:
            raise ArithmeticError('Terminal trusted deposit conservation failed')
        out.update(case=k,terminal=h)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=int,choices=range(len(GRIDS)))
    p.add_argument('--xi',type=float)
    p.add_argument('--tight',action='store_true')
    a=p.parse_args()
    print(json.dumps(run(a.grid,a.xi,a.tight),indent=2,allow_nan=False))
