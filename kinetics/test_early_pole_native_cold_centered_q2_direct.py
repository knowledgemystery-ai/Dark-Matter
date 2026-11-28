from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from early_pole_native_cold_centered_q2_direct import LIMIT,context,validated


class CenteredQ2Direct(unittest.TestCase):
    def test_frozen_windows_and_stock_parent_independent_checksum(self):
        p=Path(__file__).resolve().parent/'results'
        for k in (2,4):
            for m in (1,2):
                rows,t,f,B,sig=context(p,k,m)
                self.assertEqual(len(rows),{2:6,4:12}[k])
                self.assertEqual(rows[-1]['bounds'][1],LIMIT)
                self.assertGreater(B,0.)
                self.assertTrue(np.all(f>0.))
                z=rows[0]
                A=np.asarray(z['coeff'])
                q0=sum(z['bounds'])/2
                sample=dict(contract=dict(**sig,panel=z['panel'],bounds=z['bounds']),
                            number_total_centered_centered_q2=np.vstack((A,A[2]*q0*q0)).tolist(),
                            replayed_old_components_max_relative=0.)
                np.testing.assert_equal(validated(sample,z,sig)[:3],A)
                sample['contract']['state_sha256']='wrong'
                with self.assertRaisesRegex(ArithmeticError,'provenance'):
                    validated(sample,z,sig)

    def test_completed_stock_moment_receipts_and_affine_ordering(self):
        import json
        from early_pole_native_cold_centered_q2_direct import DATE,finish
        r=Path(__file__).resolve().parent/'results'
        p=r/f'early-pole-native-cold-centered-q2-direct-{DATE}.json'
        t=finish(r,r/f'centered-q2-direct-stock-checkpoints-{DATE}')
        self.assertEqual(t,json.loads(p.read_bytes()))
        self.assertTrue(t['centered_all_affine_cases_ordered_on_this_test'])
        self.assertTrue(.99886<t['maximum_centered_ratio_from_direct_and_bounded']<.99887)
