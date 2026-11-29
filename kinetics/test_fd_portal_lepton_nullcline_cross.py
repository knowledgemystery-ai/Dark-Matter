import json
from pathlib import Path
import unittest
import numpy as np

from fd_portal_lepton_nullcline_cross import at_force, PositivePortal


class LeptonNulllineCross(unittest.TestCase):
    def test_cancellation_and_secant_variance(self):
        p=Path(__file__).parent/'results'/'fd-portal-lepton-nullcline-cross-2026-11-29.json'
        a=json.loads(p.read_bytes())
        r=a['finite'][3]['samples'][0]
        self.assertTrue(.11<r['between_fraction']<.13)
        self.assertEqual(np.sign(r['number_rate']).tolist(),[-1.,-1.,1.])
        q,_=at_force(.3,.36,r['eta'],PositivePortal((13,36,26),tail=65.))
        self.assertLess(abs(q[:,0].sum())/q[:,6].sum(),5e-10)
        for x in a['finite']:
            for k in x['samples']:
                self.assertAlmostEqual(k['other_current_exact_finite_prediction']/k['other_current_direct'],1.,places=7)
                self.assertGreater(min(k['entropy']),0)
