import json
from pathlib import Path
import unittest

from one_to_two_q_first_parent_burden import parent_band


class ParentBurden(unittest.TestCase):
    def test_reservoir_band_additivity(self):
        a=parent_band(0.,26.)
        b=parent_band(0.,3.)+parent_band(3.,26.)
        for x,y in zip(a,b,strict=True):
            self.assertAlmostEqual(x,y,12)

    def test_late_endpoint_load_is_not_uniform_in_momentum(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-burden-2026-11-29.json'
        for z in json.loads(p.read_bytes())['cases']:
            if z['tGamma']==.02:
                self.assertTrue(.018<z['fraction_of_equilibrium_number']<.019)
                self.assertTrue(.023<z['fraction_of_equilibrium_energy']<.024)
                a=z['local_number_derivative_over_equilibrium_band_number']
                self.assertGreater(a[5],75*a[0])
