import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from fd_portal_elastic_reciprocal_box import elastic_factors,load_witness


class TestLiveBilinearWitness(TestCase):
    def test_retained_bilinear_factors_reciprocity_and_interpolation(self):
        d=Path(__file__).parent/'results'
        witness=d/'fd-portal-elastic-bilinear-live-witness-2026-11-29.json'
        self.assertEqual(len(load_witness(witness,.01)),3)
        e,a,h,k=load_witness(witness,.01,include_basis=True)
        self.assertEqual(k,'bilinear')
        self.assertEqual(h,sha256(witness.read_bytes()).hexdigest())
        q=np.array([[0.,4.03,10.1,18.8,31.,64.],[1.,7.,12.5,16.25,33.,55.]])
        x,y=np.broadcast_arrays(q[:,:,None],q[:,None,:])
        n=np.arange(len(e))
        for z in a:
            c=elastic_factors(q,e,z,k)
            np.testing.assert_array_equal(c,c.swapaxes(-1,-2))
            sym=z[np.minimum(n[:,None],n[None,:]),np.maximum(n[:,None],n[None,:])]
            g=RegularGridInterpolator((e,e),sym)(np.stack((x,y),axis=-1))
            np.testing.assert_allclose(c,g,rtol=1e-14,atol=1e-16)
            self.assertGreaterEqual(c.min(),.99-1e-14)
            self.assertLessEqual(c.max(),1.01+1e-14)

    def test_live_archive_and_energy_status(self):
        p=Path(__file__).parent/'results'
        d=json.loads((p/'fd-portal-elastic-bilinear-local-live-2026-11-29.json').read_bytes())
        load=lambda f:json.loads(gzip.decompress((p/f).read_bytes()))
        take=lambda y:np.asarray(y['finite_at_original_checkpoint'][0]['original_observables'])
        for a in d['cases'].values():
            left,right=[load(a['files'][k]) for k in ('minus','plus')]
            for k,info in ((-.01,left),(.01,right)):
                self.assertEqual(info['elastic_witness_basis'],'bilinear')
                self.assertEqual(info['witness_strength'],k)
                self.assertEqual(info['elastic_witness_sha256'],d['witness_sha256'])
                self.assertLess(np.max(np.abs(info['energy_closure_relative_to_transferred_heat'])),2.2e-5)
            np.testing.assert_array_equal((take(right)-take(left))/2,a['live_odd'])
