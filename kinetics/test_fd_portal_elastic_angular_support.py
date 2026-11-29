from unittest import TestCase

import numpy as np
from scipy.special import expit, roots_legendre

from fd_portal_pair_elastic_mixed_tangent import (
    _retained_polar_fraction, elastic_rows, leptons, redistrib,
)


class TestElasticAngleCap(TestCase):
    def test_angular_area_and_first_moment(self):
        center=np.array([2.,4.,6.,1.,6.])
        spread=np.array([1.,2.,1.,0.,0.])
        frac=_retained_polar_fraction(center,spread,4.)
        np.testing.assert_array_equal(frac,[1.,.5,0.,1.,0.])
        r,w=roots_legendre(9)
        m=frac[:,None]*(r+1)-1
        weights=frac[:,None]*w
        upper=2*frac-1
        np.testing.assert_allclose(weights.sum(1),1.+upper,rtol=0.,atol=7e-16)
        np.testing.assert_allclose((weights*m).sum(1),(upper*upper-1)/2,rtol=0.,atol=7e-16)

    def test_common_cap_reciprocity_and_exact_untouched_blocks(self):
        T,D,cut,cap=.047,.030,42.,.130
        n_closed=n_open=n_partial=0
        for m in leptons[:2]:
            old=elastic_rows(T,D,m,10,cut)
            new=elastic_rows(T,D,m,10,cut,energy_ceiling=cap)
            for (E,W),(e,w) in zip(old,new,strict=True):
                live=w.sum(axis=(1,2))>0
                n_closed+=int((~live).sum())
                np.testing.assert_array_less(e[live],cap)
                same=np.all(e==E,axis=1)&live
                n_open+=int(same.sum())
                n_partial+=int((live&~same).sum())
                np.testing.assert_array_equal(w[same],W[same])
                nw=w[live]
                q=e[live]
                a=np.exp((q[:,:,None]-q[:,None,:])/T)
                np.testing.assert_allclose(nw,nw.swapaxes(1,2)*a,rtol=4e-13,atol=1e-280)
                f=expit(.12-q/T)
                R=nw*f[:,:,None]*(1-f[:,None,:])
                np.testing.assert_allclose(R,R.swapaxes(1,2),rtol=4e-13,atol=1e-280)
                k=expit(-q/(T*1.2))
                z=redistrib(nw*k[:,:,None]*(1-k[:,None,:]))
                if nw.size:
                    self.assertLess(abs(z.sum()),1e-13*nw.sum())
        self.assertGreater(min(n_closed,n_open,n_partial),0)
