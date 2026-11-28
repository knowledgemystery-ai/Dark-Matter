from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from finite_mass_qed_native_third_transfer_azimuth_canary import RAW_SHA

D=Path(__file__).parent/'results'


class TestIndependentNearZeroSigns(unittest.TestCase):
    def test_tiny_but_distinct_exact_signs(self):
        z=[json.loads((D/f'native-third-crossing-neighbor-p{i}-2026-11-28.json').read_bytes()) for i in (222,223)]
        self.assertEqual([x['strict_binary_kinematic_sign'] for x in z],[-1,1])
        self.assertEqual(z[0]['bracket'][1],z[1]['bracket'][0])
        self.assertEqual(z[0]['crossing_cut'],z[1]['crossing_cut'])
        for x,s in zip(z,[-1,1],strict=True):
            self.assertEqual(x['archive_sha256'],RAW_SHA)
            q=F(x['q'])
            w=F(.002305223782122649)
            m=F(.0008672414471781534)
            self.assertGreater(s*(q*q+m*m-w*w),0)
            self.assertLess(x['relative_gross'],1.9e-15)
        self.assertLess(z[1]['stable_transfer_energy'],4e-10)


if __name__=='__main__':
    unittest.main()
