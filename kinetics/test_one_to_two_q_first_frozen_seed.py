import unittest
from one_to_two_q_first_frozen_seed import Q_MIN, Q_MAX, E_HI, coefficient, emin, run


class QFirstFrozenSeed(unittest.TestCase):
    def test_exact_support_and_common_temperature(self):
        self.assertAlmostEqual(emin(Q_MIN),E_HI,places=12)
        self.assertAlmostEqual(emin(Q_MAX),E_HI,places=12)
        self.assertLess(coefficient(.001,1.),0)
        self.assertEqual(coefficient(Q_MIN,.99),0)

    def test_independent_initial_peak_excluded_by_stock_angles(self):
        a=run()
        p=a['peaks'][3]
        self.assertTrue(.00086<p['q_peak']<.00087)
        self.assertLess(p['peak_exact_E_quadrature_relative_error'],2e-10)
        q={v['global_angle_nodes']:v for v in a['angular_direct_event_coverage']}
        self.assertFalse(q[120]['covers_peak'])
        self.assertFalse(q[138]['covers_peak'])
        self.assertTrue(q[139]['covers_peak'])
        a,b=[x['source_T3'] for x in a['spontaneous_under_q_001']]
        self.assertTrue(0<b<a)
