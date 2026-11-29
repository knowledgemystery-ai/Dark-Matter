"""Refine only the daughter receiving chart of the exact mass90 event nodes."""
from hashlib import sha256
import numpy as np
from scipy.special import expit

from one_to_two_massive_donor_event_stage import M, Trial, interpolation, moment_sample
from one_to_two_q_first_geometry_fixture import build


def signature(k):
    a=sha256()
    for arr in (k.parentE,k.qphi,k.direct_chi_energy,k.rateprefactor,k.parent_fermi):
        a.update(np.asarray(arr,dtype='<f8').tobytes())
    return a.hexdigest()


class Grid240(Trial):
    def __init__(self,m):
        super().__init__(m)
        if m!=.9*M:raise ValueError('Only the anonymous exact 90 percent mass diagnostic')
        raw=signature(self)
        k=build(2,receiving_n=240)
        for i in ('nq','edges','avg_q','phi_volume','chi_volume'):
            setattr(self,i,getattr(k,i))
        d,w=moment_sample(self.edges,m,32)
        self.chi_energy=np.sum(d*w,axis=1)/np.sum(w,axis=1)
        self.ip,self.wp=interpolation(self.qphi,self.avg_q)
        self.ic,self.wc=interpolation(self.direct_chi_energy,self.chi_energy)
        q=(1-self.wp)*self.avg_q[self.ip]+self.wp*self.avg_q[self.ip+1]
        c=(1-self.wc)*self.chi_energy[self.ic]+self.wc*self.chi_energy[self.ic+1]
        y=np.r_[1/np.expm1(self.avg_q+.12),expit(.12-self.chi_energy)]
        net,g,blocked=self.event(y)
        if (signature(self)!=raw or len(self.wp)!=25660 or max(abs(q+c-self.parentE))>2e-14
             or max(abs(net)/g)>5e-14 or blocked.any()):
            raise ArithmeticError('Same positive exact events and receiving thermal/energy identities required')
        self.fixed_event_sha256=raw
