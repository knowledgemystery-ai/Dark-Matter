"""Factor the Cartesian event-deposition stencil into its two marginals."""
import numpy as np

from one_to_two_entropy_event_capacity_limiter import factor


class FactorizedStage:
    def __init__(self,k):
        self.k=k
        self.n=k.nq
        self.p=(k.ip,k.ip+1,1-k.wp,k.wp)
        self.c=(k.ic,k.ic+1,1-k.wc,k.wc)
        if any(not np.isfinite(x).all() or np.min(x)<0 or np.max(x)>1 for x in (*self.p[2:],*self.c[2:])):
            raise ArithmeticError('Positive deposition weights required')
        for wp in self.p[2:]:
            for wc in self.c[2:]:
                if not np.array_equal((wp*wc)>0,(wp>0)&(wc>0)):
                    raise ArithmeticError('Pair-stencil activity may not be lost to underflow')

    def deposit(self,d,s):
        lo,hi,w,v=s
        return np.bincount(lo,weights=w*d,minlength=self.n)+np.bincount(hi,weights=v*d,minlength=self.n)

    @staticmethod
    def take_min(f,s):
        lo,hi,w,v=s
        return np.minimum(np.where(w>0,f[lo],1.),np.where(v>0,f[hi],1.))

    def step(self,y,h):
        k=self.k;n=self.n;p=y[:n];c=y[n:]
        z,g,_=k.event(y)
        minus=-np.minimum(z,0)*h
        plus=np.maximum(z,0)*h
        a=factor(p*k.phi_volume,self.deposit(minus,self.p))
        b=factor(c*k.chi_volume,self.deposit(minus,self.c))
        u=factor((1-c)*k.chi_volume,self.deposit(plus,self.c))
        lm=np.minimum(self.take_min(a,self.p),self.take_min(b,self.c))
        lp=self.take_min(u,self.c)
        q=z*np.where(z<0,lm,lp)
        dp=self.deposit(q,self.p)
        dc=self.deposit(q,self.c)
        y1=y+h*np.r_[dp/k.phi_volume,dc/k.chi_volume]
        if not np.isfinite(y1).all() or y1.min()<0 or y1[n:].max()>1:
            raise ArithmeticError('Factorized stage must satisfy both capacities without clipping')
        return y1,float(np.dot(k.parentE,q)),float(np.dot(k.parentE,g)),float(np.dot(k.parentE,abs(z-q)))
