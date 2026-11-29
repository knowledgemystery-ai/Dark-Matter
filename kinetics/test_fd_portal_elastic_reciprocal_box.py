import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import numpy as np
from scipy.special import expit
from fd_portal_elastic_reciprocal_box import elastic_factors,load_witness
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi


class TestReciprocalBox(TestCase):
    def test_reciprocal_factor_and_thermal_balance(self):
        edges=np.array([0.,4.,12.,64.])
        shape=(3,3,3)
        c=np.linspace(-1,1,np.prod(shape)).reshape(shape)
        T=.0477
        for i,m in enumerate(leptons):
            for E,W in elastic_rows(T,T,m,7,42.):
                q=np.sqrt((E-mchi)*(E+mchi))/T
                mat=elastic_factors(q,edges,1.+.01*c[i])
                np.testing.assert_array_equal(mat,mat.swapaxes(-1,-2))
                h=expit(.3-E/T)
                P=W*mat*h[:,:,None]*(1-h[:,None,:])
                np.testing.assert_allclose(P,P.swapaxes(-1,-2),rtol=2e-14,atol=1e-300)
        with TemporaryDirectory() as td:
            p=Path(td)/'w.json'
            p.write_text(json.dumps(dict(edges=edges.tolist(),witness=c.ravel().tolist())))
            self.assertEqual(load_witness(p,.01)[1].shape,shape)
            with self.assertRaises(ValueError):
                load_witness(p,.011)
