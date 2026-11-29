import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
from scipy.special import expit
import numpy as np


class TestMomentNullspace(TestCase):
    def test_sparse_archived_witness_preserves_physical_columns(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-nonthermal-moment-null-2026-11-29.json').read_bytes())
        raw=gzip.decompress((p/r['witness_file']).read_bytes())
        self.assertEqual(sha256(raw).hexdigest(),r['witness_uncompressed_sha256'])
        w=json.loads(raw)
        for key,file in r['source_files'].items():
            a=json.loads(gzip.decompress((p/file).read_bytes()))['endpoint_profile']
            q=np.asarray(a['comoving_pivots'])
            vol=np.asarray(a['control_volume'])
            d=a['dark_chart_D0']
            m=a['fermion_mass']
            px=d*np.exp(-a['terminal_expansion'])*q
            read=d*np.exp(-a['observable_expansion'])*q
            E=np.hypot(m,px)
            P=px*px/(3*E)
            W=read*read/(np.hypot(m,read)+m)*expit(np.log(np.maximum(q,1e-200)/32.)/.18)
            n0=np.asarray(a['trajectories'][0]['cell_number_increment'])
            N=np.asarray(a['reference_grid_occupation'])*vol+n0
            for entries,rec in zip(w[key],r['cases'][key]['results'],strict=True):
                x=np.zeros_like(q)
                B=np.abs(n0).sum()*rec['variation_fraction_of_retained_collision']
                for i,value in entries: x[i]=value
                self.assertLess(abs(x.sum()),1e-8)
                self.assertLess(abs(x@E)/E[-1],1e-8)
                if rec['pressure_held']:
                    self.assertLess(abs(x@P)/P[-1],1e-8)
                self.assertTrue(np.all((N+B*x)>=-3e-16*B))
                self.assertTrue(np.all((N+B*x)<=vol+3e-16*B))
                self.assertLessEqual(np.abs(x).sum(),1+1e-8)
                self.assertAlmostEqual(B*(x@W)/rec['absolute_warm_change'],1.,places=9)
