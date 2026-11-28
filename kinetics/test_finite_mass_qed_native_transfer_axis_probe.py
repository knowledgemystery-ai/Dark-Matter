import unittest
import numpy as np

from finite_mass_qed_native_transfer_axis_probe import PLAN,analyze


def fake():
    values=[1.1,1.,1.,1.01,1.002,1.0001,1.0121]
    return [dict(config=label,orders=[u,v,a],mirror=m,coefficients=[2.,x,2.-x],
                 support_counts=[3,3,0],q=.0029,panel=227,limits=[.0028,.003],
                 archive_sha256=['a','b'],transfer_sign=1,mass=.0008,k=.0015,
                 omega=.0023,residue=202.,angular_panels=4)
            for (label,u,v,a,m),x in zip(PLAN,values,strict=True)]


class TestAxisProbe(unittest.TestCase):
    def test_separate_axis_and_combined(self):
        r=analyze([fake()])[0]
        self.assertEqual(r['largest_local_inverse_axis'],'cosine')
        np.testing.assert_allclose(r['by_single_axis'],[[0,.01,-.005],[0,.002,-.001],
                                                        [0,.0001,-.00005]],atol=2e-16)
        np.testing.assert_allclose(r['nonadditivity'],0.,atol=3e-16)

    def test_unaccepted_stock_mirror(self):
        rows=fake()
        rows[2]['coefficients'][0]*=1.00001
        with self.assertRaisesRegex(ArithmeticError,'stock control'):
            analyze([rows])

    def test_incomplete(self):
        with self.assertRaisesRegex(ArithmeticError,'All frozen'):
            analyze([fake()[:-1]])

    def test_mutated_topology(self):
        rows=fake()
        rows[3]['q']+=2e-4
        with self.assertRaisesRegex(ArithmeticError,'topology'):
            analyze([rows])


if __name__=='__main__':
    unittest.main()
