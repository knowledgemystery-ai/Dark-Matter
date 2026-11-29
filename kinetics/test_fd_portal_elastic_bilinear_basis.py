import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from fd_portal_elastic_bilinear_basis import coordinate_weights,lift


class TestBilinearBasis(TestCase):
    def test_convex_interpolation_against_independent_tensor_oracle(self):
        old=np.array([0.,2.,7.,64.])
        new=np.sort(np.r_[old,(old[1:]+old[:-1])/2])
        j,w=coordinate_weights(new,old)
        np.testing.assert_allclose((1-w)*old[j]+w*old[j+1],new,rtol=0,atol=1e-14)
        self.assertTrue(np.all((0<=w)&(w<=1)))
        idx=np.minimum(np.arange(4)[:,None],np.arange(4)[None,:])
        idy=np.maximum(np.arange(4)[:,None],np.arange(4)[None,:])
        source=np.cos(.24*(idx+1)*(idy+1)+np.arange(3)[:,None,None])
        out=np.asarray(lift(old,new,source)).reshape(3,len(new),len(new))
        X=np.stack(np.meshgrid(new,new,indexing='ij'),axis=-1)
        for f,t in enumerate(source):
            expect=RegularGridInterpolator((old,old),t)(X)
            np.testing.assert_allclose(out[f],expect,rtol=2e-14,atol=1e-15)
            np.testing.assert_allclose(out[f],out[f].T,rtol=2e-14,atol=1e-15)

    def test_archived_basis_receipts_and_lift(self):
        p=Path(__file__).parent/'results'
        d=json.loads((p/'fd-portal-elastic-bilinear-basis-2026-11-29.json').read_bytes())
        for n,t in d['archive'].items():
            a={}
            for k,v in t.items():
                g=gzip.decompress(b''.join((p/f).read_bytes() for f in v['parts']))
                self.assertEqual(sha256(g).hexdigest(),v['native_sha256'])
                a[k]=json.loads(g)
            old,new=a['13'],a['25']
            r=d['results'][n]
            H=np.asarray(new['heat'])
            H/=abs(H).sum(axis=1)[:,None]
            W=np.asarray(new['integrated'])[:,5]
            x=lift(old['edges'],new['edges'],r['coarse']['time_local']['witness'])
            np.testing.assert_allclose(.01*x@W/W.sum(),r['lifted_warm'],rtol=5e-10,atol=1e-15)
            self.assertLess(np.max(abs(.01*H@x)),1e-10)
            z=r['refined']['time_local']['witness']
            self.assertGreater(.01*np.array(z)@W/W.sum(),r['lifted_warm'])
            self.assertLess(np.max(abs(.01*H@z)),1e-10)
