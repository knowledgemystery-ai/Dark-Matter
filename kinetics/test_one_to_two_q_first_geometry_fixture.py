import unittest
from one_to_two_q_first_geometry_fixture import run


class QFirstGeometry(unittest.TestCase):
    def test_static_higher_order_has_reliable_initial_source(self):
        a=run(2)
        b=run(3)
        self.assertEqual((a['events'],b['events']),(45598,102363))
        self.assertLess(max(map(abs,a['relative_errors'])),5e-6)
        self.assertLess(max(map(abs,b['relative_errors'])),3e-9)
        self.assertLess(b['all_quantum_thermodynamic_static_gates'][
                           'common_T_all_events_max_relative_gross_residual'],3e-14)
