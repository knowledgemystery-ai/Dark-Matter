from unittest import TestCase

import numpy as np

from fd_portal_pair_source_epoch_ledger import partition, quantile_bracket


class TestEpochLedger(TestCase):
    def test_positive_directions_integrate_independently_with_scale(self):
        def source(x):
            return np.array([1., x]), 2e-16

        edges, rows, error = partition(1., lambda x: (1 + x,), source, 8, 3)
        self.assertTrue(np.all(rows > 0))
        np.testing.assert_allclose(rows.sum(axis=0), [3/2, 5/6], rtol=2e-15)
        np.testing.assert_allclose(edges, np.linspace(0, 1, 9))
        self.assertEqual(error, 2e-16)
        with self.assertRaises(ArithmeticError):
            partition(1., lambda x: (1.,), lambda x: ([-1., 2.], 0), 8, 3)

    def test_quantile_brackets_use_positive_source_not_signed_net(self):
        edges = np.linspace(0., 4., 5)
        a = quantile_bracket([.4, .2, .39, .01], edges, lambda d: 10-d, (.5, .9))
        self.assertEqual(a, {'0.5': {'dx': [1., 2.], 'T_visible': [9., 8.]},
                             '0.9': {'dx': [2., 3.], 'T_visible': [8., 7.]}})
        with self.assertRaises(ValueError):
            quantile_bracket([.2, -.1, 0., .1], edges, lambda d: d)
