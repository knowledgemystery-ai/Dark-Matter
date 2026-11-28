import json
from pathlib import Path
import unittest

from early_pole_native_d8_three_aperture_corridor import bounds

D=Path(__file__).parent/'results'


class TestThreeApertureCorridor(unittest.TestCase):
    def test_middle_is_limiting_for_both_nested_corridors(self):
        a=json.loads((D/'early-pole-native-d8-three-aperture-corridor-2026-11-28.json').read_bytes())
        b=bounds(a['pattern_by_level_and_aperture'],a['apertures'],a['held_n'])
        self.assertEqual(b,a['corridors'])
        number,all_moments=b
        self.assertEqual(number['lower_limit']['level'],4)
        self.assertEqual(number['lower_limit']['aperture'],[5e-6,8e-6])
        self.assertEqual(all_moments['lower_limit']['moment'],2)
        self.assertGreater(all_moments['strict_open_interval'][0],number['strict_open_interval'][0])
        self.assertEqual(number['upper_limit'],all_moments['upper_limit'])
        self.assertEqual(number['upper_limit']['level'],8)
        self.assertGreater(a['apertures'][-1][0],a['apertures'][1][1])

    def test_unresolved_sign_refused(self):
        x=dict(roots=[[1.,2.]]*3,signs=[0,-1,-1])
        with self.assertRaisesRegex(ArithmeticError,'unresolved'):
            bounds([[x]*3]*3,[[1,2],[2,3],[4,5]],1.4)


if __name__=='__main__':
    unittest.main()
