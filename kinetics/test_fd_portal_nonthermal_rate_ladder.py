from unittest import TestCase
from fd_portal_finite_nonthermal_bath import resolve_rates


class TestRateLadder(TestCase):
    def test_default_and_valid_custom_rates(self):
        self.assertEqual(resolve_rates(True,None),(1,))
        self.assertEqual(resolve_rates(False,None),(1,2,4))
        self.assertEqual(resolve_rates(False,[.25,.5,1.,2.,4.]),(.25,.5,1.,2.,4.))

    def test_invalid_rate_ladder(self):
        for flag,values in ((True,[1.]),(False,[]),(False,[1.,1.]),(False,[2.,1.]),
                            (False,[0.,1.]),(False,[1.,5.]),(False,[float('nan')])):
            with self.assertRaises(ValueError):
                resolve_rates(flag,values)
