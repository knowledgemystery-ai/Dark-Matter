from pathlib import Path
import hashlib
from tempfile import TemporaryDirectory
import unittest

from early_pole_native_d8_central_exact_chart_comparison import (
    DATE,ORIGINAL_SUBBAND_SHA,STOCK_COLUMNS,baselines,bounds_of_own_number_neutral,exact_stock_fields,fixed,run)


class CentralExactChartComparison(unittest.TestCase):
    def test_two_complete_exact_baselines(self):
        root=Path(__file__).resolve().parent/'results'
        p=root/f'early-pole-fine-d4-cold-subband-enclosure-{DATE}.json'
        self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),ORIGINAL_SUBBAND_SHA)
        a,b,n,_=baselines(root)
        self.assertEqual([len(a[0]),len(b[0])],[10,15])
        self.assertEqual([fixed(x,n)['observed_sign'] for x in (a,b)],[-1,1])
        for x in (a,b):
            y=bounds_of_own_number_neutral(x)
            self.assertLess(y['centered_net_at_own_number_root_box'][1],0.)
            for u in y['root_lower_upper']:
                self.assertTrue(u[0]<u[1]<u[2])

    def test_original_gate_runs_first_and_rejects_partial(self):
        root=Path(__file__).resolve().parent/'results'
        with TemporaryDirectory() as d:
            a,b=[Path(d)/f'mesh{i}.jsonl' for i in (1,2)]
            for p in (a,b): p.write_text('')
            with self.assertRaisesRegex(ArithmeticError,'Complete ordered exact native D8 panels'):
                run(root,[a,b])

    def test_downstream_tag_check_does_not_accept_an_alternate_method(self):
        p=dict.fromkeys(STOCK_COLUMNS)
        p['coeff']=[[1,2,3],[4,5,6],[7,8,9]]
        self.assertEqual(exact_stock_fields([p]).shape,(1,3,3))
        with self.assertRaisesRegex(ArithmeticError,'original stock fields'):
            exact_stock_fields([dict(p,mirror_azimuth=True)])
