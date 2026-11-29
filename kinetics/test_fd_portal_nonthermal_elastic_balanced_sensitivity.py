import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_elastic_balanced_sensitivity import certify


class TestBalancedSensitivity(TestCase):
    def test_box_witness_keeps_all_declared_constraints(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-elastic-balanced-sensitivity-2026-11-29.json'
        for row in json.loads(p.read_bytes())['cases'].values():
            M=np.array(row['per_bin_signed'])
            new=certify(M,np.array(row['edges']))
            for i,(k,a) in enumerate(row['tests'].items(),1):
                x=np.array(a['symmetric_relative_rate_witness'])
                self.assertTrue(np.all((-1<=x)&(x<=1)))
                self.assertTrue(np.all((1+.01*x)>0))
                c=x@M
                np.testing.assert_allclose(c[:i]/np.max(abs(M[:,:i]),axis=0),0.,atol=1e-8)
                self.assertAlmostEqual(a['units_per_one_percent_rate_box'],.01*c[3]/M[:,3].sum())
                self.assertAlmostEqual(new['tests'][k]['units_per_one_percent_rate_box'],
                                       a['units_per_one_percent_rate_box'])
                self.assertLess(a['scaled_primal_dual_gap'],1e-8)
