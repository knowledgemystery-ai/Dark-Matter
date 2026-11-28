from pathlib import Path
import json
import unittest

from fd_portal_entropy_slew_clock_exact_certificate import CAPS

D=Path(__file__).parent/'results'


class TestExactSlewReceipt(unittest.TestCase):
    def test_both_frozen_mesh_settings_and_certificates(self):
        r=json.loads((D/'fd-portal-entropy-slew-limited-exact-clock-budget-2026-11-28.json').read_bytes())
        self.assertEqual(len(r['edges']),9)
        self.assertEqual(len(r['rows']),2)
        self.assertEqual(r['table_input_sha256'],'906d2b43bfd925c65aea3ff25ce2840cf5da7a49fcf31d8190199ae1004168ad')
        for mesh in r['rows']:
            w=mesh['cases']
            self.assertEqual([x['normalized_midpoint_slew_cap'] for x in w],list(CAPS))
            q=[x['exact_binary_input_clock_interval'] for x in w]
            self.assertTrue(all(a[0]>b[1] for a,b in zip(q[:-1],q[1:],strict=True)))
            self.assertTrue(all(x['rational_primal_determinant']>0 and x['rational_max_first_diagonal']<0 for x in w))
            self.assertLess(max(b-a for a,b in q),1e-12)
            self.assertGreater(q[-1][0],mesh['unrestricted_reference_area_interval'][1])


if __name__=='__main__':
    unittest.main()
